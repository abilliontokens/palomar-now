"""Fill the dossier HTTP cache for every ranked Q3 candidate (dossier.py reads the same cache).

One thread per remote service, each with its own client, so a slow service does not hold up
the others and each host still sees one request at a time at dossier.py's rate limits (IRSA:
two threads, light curves and cutouts). Resumable: cached replies are skipped, failures are
retried in up to --passes passes. Progress: logs/prefetch.console, one line per service every
ten minutes.
"""
import argparse
import csv
import sys
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--root", default=".")
ap.add_argument("--ranking", default="results/candidates/q3_ranking.csv")
ap.add_argument("--flashes", default="results/main_shadow_flashes.parquet")
ap.add_argument("--cache-dir", default="data/dossier_cache")
ap.add_argument("--services", default="gaia,skybot,mpchecker,tns,objects,cutouts,legacy")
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
    # Fink is skipped: it had no cutout for any of these one-off alerts.
    kinds = [D.irsa_cutout(client, cand, k) for k in D.CUTOUT_KINDS]
    return all(k is not None for k in kinds)


def legacy(client, cand):
    client.fetch("legacy", "GET", D.survey_links(cand)["legacy_cutout_url"], timeout=120)
    return True


TNS_CONE_DEG = 2.0
TNS_PAGE = 500


def tns_params(s: dict) -> dict:
    """The query dossier.tns_search makes for one candidate (its cache identity)."""
    return {"ra": s["ra"], "decl": s["dec"], "radius": 5.0, "coords_unit": "arcsec", "format": "csv"}


def run_tns(cands: list[dict]):
    """TNS public search allows two cone searches a minute, so one wide cone serves every
    candidate inside it; each candidate's rows within 5 arcsec are stored as the reply to its
    own 5 arcsec query. A cone that fills a page is split."""
    import requests

    cache = D.DiskCache(Path(args.cache_dir))
    summ = [D.candidate_summary(c) for c in cands]
    ident = [D.HttpClient.identity("tns_public", "GET", D.TNS_SEARCH_URL, tns_params(s)) for s in summ]
    left = np.array([cache.get("tns_public", i)[0] is None for i in ident])
    ra, dec = (np.array([s[k] for s in summ], dtype=float) for k in ("ra", "dec"))
    session = requests.Session()
    session.headers.update({"User-Agent": D.UA})
    n = 0
    radius = TNS_CONE_DEG
    while left.any():
        i = np.flatnonzero(left)[0]
        time.sleep(31)
        try:
            r = session.get(D.TNS_SEARCH_URL, timeout=180, params={
                "ra": ra[i], "decl": dec[i], "radius": radius * 3600 + 5, "coords_unit": "arcsec",
                "format": "csv", "num_page": TNS_PAGE})
        except requests.RequestException as exc:
            print(f"tns: {exc!r}", flush=True)
            continue
        lines = [ln for ln in r.text.splitlines() if ln.strip()]
        if r.status_code != 200 or not lines or not lines[0].lstrip().startswith('"ID"'):
            wait = int(r.headers.get("x-cone-rate-limit-reset", 120)) + 5
            print(f"tns: HTTP {r.status_code}, waiting {wait} s", flush=True)
            time.sleep(wait)
            continue
        if len(lines) - 1 >= TNS_PAGE:
            radius /= 2
            continue
        head = next(csv.reader(lines[:1]))
        rows = list(csv.reader(lines[1:]))
        inside = np.flatnonzero(left & (D.angular_sep_arcsec(ra, dec, ra[i], dec[i]) <= radius * 3600))
        if rows:
            c = SkyCoord([f"{x[head.index('RA')]} {x[head.index('DEC')]}" for x in rows], unit=("hourangle", "deg"))
        meta = {"service": "tns_public", "url": D.TNS_SEARCH_URL, "status": 200,
                "fetched_at": time.strftime("%FT%T+00:00", time.gmtime()),
                "cone": {"ra": ra[i], "dec": dec[i], "radius_deg": radius, "rows": len(rows)}}
        for k in inside:
            near = np.flatnonzero(D.angular_sep_arcsec(c.ra.deg, c.dec.deg, ra[k], dec[k]) <= 5.0) if rows else []
            body = "\n".join([lines[0], *(lines[1 + j] for j in near)]) + "\n"
            cache.put("tns_public", ident[k], body.encode(), {**meta, "bytes": len(body)})
        left[inside] = False
        radius = TNS_CONE_DEG
        n += 1
        if n % 20 == 1:
            print(f"{time.strftime('%F %T')} tns: {n} cones, {int(left.sum())} candidates left "
                  f"(last cone {len(rows)} objects, {len(inside)} candidates)", flush=True)
    print(f"{time.strftime('%F %T')} tns: DONE after {n} cones", flush=True)


OBJECTS_TABLE = "ztf_objects_dr24"
OBJECTS_BATCH = 200


def run_objects(cands: list[dict]):
    """ZTF data-release objects within 5 arcsec of every candidate, by TAP table upload.

    Replaces one light-curve request per candidate (30 s each on average)."""
    import io

    import requests
    from astropy.table import Table

    cache = D.DiskCache(Path(args.cache_dir))
    todo = [s for s in map(D.candidate_summary, cands) if cache.get("irsa_objects", str(s["candid"]))[0] is None]
    sql = (f"SELECT u.candid, o.oid, o.ra, o.dec, o.nobs, o.ngoodobs, o.medianmag FROM {OBJECTS_TABLE} AS o, "
           "TAP_UPLOAD.u AS u WHERE CONTAINS(POINT('ICRS', o.ra, o.dec), "
           f"CIRCLE('ICRS', u.ra, u.dec, {5.0 / 3600.0!r})) = 1")
    fails = 0
    for lo in range(0, len(todo), OBJECTS_BATCH):
        batch = todo[lo:lo + OBJECTS_BATCH]
        buf = io.BytesIO()
        Table(rows=[(s["candid"], s["ra"], s["dec"]) for s in batch], names=("candid", "ra", "dec")).write(buf, format="votable")
        for attempt in range(4):
            try:
                r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", timeout=900, headers={"User-Agent": D.UA},
                                  data={"QUERY": sql, "FORMAT": "csv", "MAXREC": 200000, "UPLOAD": "u,param:t",
                                        "REQUEST": "doQuery", "LANG": "ADQL"}, files={"t": ("t.vot", buf.getvalue())})
                r.raise_for_status()
                if not r.text.startswith("candid,oid"):
                    raise ValueError(r.text[:200])
                break
            except (requests.RequestException, ValueError) as exc:
                print(f"objects: batch {lo}: {exc!r}"[:300], flush=True)
                time.sleep(30)
        else:
            fails += len(batch)
            continue
        got = pd.read_csv(io.StringIO(r.text))
        for s in batch:
            g = got[got["candid"] == s["candid"]]
            sep = D.angular_sep_arcsec(g["ra"].to_numpy(float), g["dec"].to_numpy(float), s["ra"], s["dec"])
            rows = [{"oid": int(o), "n_epochs": int(n), "n_good": int(k), "min_sep_arcsec": float(d),
                     "mag_median": float(m) if k else None}
                    for o, n, k, m, d in zip(g["oid"], g["nobs"], g["ngoodobs"], g["medianmag"], sep)]
            cache.put("irsa_objects", str(s["candid"]), D.json.dumps(rows).encode(),
                      {"service": "irsa_objects", "table": OBJECTS_TABLE,
                       "fetched_at": time.strftime("%FT%T+00:00", time.gmtime())})
        print(f"{time.strftime('%F %T')} objects: {lo + len(batch)}/{len(todo)}, {len(got)} rows", flush=True)
    print(f"{time.strftime('%F %T')} objects: DONE, {fails} missing", flush=True)


CHECKS = {
    "skybot": lambda c, x: D.skybot_cone(c, x)["ok"],
    "mpchecker": lambda c, x: D.mpchecker(c, x)["ok"],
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
threads = [threading.Thread(target={"tns": run_tns, "objects": run_objects}[s], args=(cands,), name=s) if s in ("tns", "objects") else
           threading.Thread(target=run, args=(s, cands), name=s) for s in args.services.split(",")]
for t in threads:
    t.start()
for t in threads:
    t.join()
