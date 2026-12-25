"""Fill the dossier HTTP cache for every ranked Q3 candidate (dossier.py reads the same cache).

One thread per remote service, each with its own client, so a slow service does not hold up
the others and each host still sees one request at a time at dossier.py's rate limits (IRSA:
two threads, light curves and cutouts). Resumable: cached replies are skipped, failures are
retried in up to --passes passes. Progress: logs/prefetch.console, one line per service every
ten minutes.
"""
import argparse
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--root", default=".")
ap.add_argument("--ranking", default="results/candidates/q3_ranking.csv")
ap.add_argument("--flashes", default="results/main_shadow_flashes.parquet")
ap.add_argument("--cache-dir", default="data/dossier_cache")
ap.add_argument("--services", default="gaia,skybot,mpchecker,tns,lightcurve,cutouts,legacy")
ap.add_argument("--passes", type=int, default=3)
args = ap.parse_args()
root = Path(args.root)


def load_candidates() -> list[dict]:
    """The parts of dossier.load_candidate the remote checks use, in rank order."""
    rank = pd.read_csv(args.ranking, dtype={"night": str})
    want = set(rank["candid"])
    flash = pd.read_parquet(args.flashes, columns=["candid", "jd_mid"])
    jd_mid = flash[flash["candid"].isin(want)].set_index("candid")["jd_mid"].to_dict()
    alerts = {}
    for night, g in rank.groupby("night"):
        t = pq.read_table(root / "data" / "alerts" / night / "oneoff.parquet",
                          filters=[("candid", "in", g["candid"].tolist())],
                          columns=["candid", "objectId", "pid", "fid", "ra", "dec", "jd", "pdiffimfilename"])
        alerts.update({r["candid"]: r for r in t.to_pylist()})
    return [{"candid": int(c), "night": n, "alert": alerts[c], "jd_mid": float(jd_mid[c])}
            for c, n in zip(rank["candid"], rank["night"])]


def cutouts(client, cand):
    kinds = [D.fink_cutout(client, cand["alert"].get("objectId"), k, cand["candid"])
             or D.irsa_cutout(client, cand, k) for k in D.CUTOUT_KINDS]
    return all(k is not None for k in kinds)


def legacy(client, cand):
    client.fetch("legacy", "GET", D.survey_links(cand)["legacy_cutout_url"], timeout=120)
    return True


CHECKS = {
    "skybot": lambda c, x: D.skybot_cone(c, x)["ok"],
    "mpchecker": lambda c, x: D.mpchecker(c, x)["ok"],
    "tns": lambda c, x: D.tns_search(c, x)["ok"],
    "lightcurve": lambda c, x: D.irsa_lightcurve(c, x)["ok"],
    "cutouts": cutouts,
    "legacy": legacy,
}


def run(service: str, cands: list[dict]):
    client = D.HttpClient(cache=D.DiskCache(Path(args.cache_dir)))
    t0 = last = time.time()

    def report(done, n, bad, p):
        print(f"{time.strftime('%F %T')} {service}: pass {p} {done}/{n}, failed {bad}, "
              f"{client.n_requests} requests, {(time.time() - t0) / max(1, client.n_requests):.1f} s/request", flush=True)

    todo = cands
    for p in range(1, args.passes + 1):
        failed = []
        if service == "gaia":
            for lo in range(0, len(todo), D.GAIA_BATCH):
                D.prefetch_gaia(client, todo[lo:lo + D.GAIA_BATCH])
                if time.time() - last > 600:
                    last = time.time()
                    report(lo, len(todo), 0, p)
            failed = [c for c in todo if client.cache.get(
                "gaia", D._gaia_identity(D.candidate_summary(c), D.GAIA_QUERY_RADIUS_AS))[0] is None]
        else:
            for i, c in enumerate(todo):
                try:
                    ok = CHECKS[service](client, c)
                except Exception:
                    ok = False
                if not ok:
                    failed.append(c)
                if time.time() - last > 600:
                    last = time.time()
                    report(i + 1, len(todo), len(failed), p)
        report(len(todo), len(todo), len(failed), p)
        todo = failed
        if not todo:
            break
        time.sleep(60)
    print(f"{time.strftime('%F %T')} {service}: DONE, {len(todo)} still missing", flush=True)


cands = load_candidates()
print(f"{len(cands)} candidates", flush=True)
threads = [threading.Thread(target=run, args=(s, cands), name=s) for s in args.services.split(",")]
for t in threads:
    t.start()
for t in threads:
    t.join()
