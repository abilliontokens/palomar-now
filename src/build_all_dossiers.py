"""Dossiers for every ranked Q3 candidate, from the local tables and the reply cache only.

prefetch_dossiers.py asks the remote services beforehand; this script never uses the network,
so a reply that is not in the cache becomes "not checked" in the checklist. Work is split by
night over --workers processes. Resumable: a candidate with a dossier.json is skipped unless
--rebuild. At the end results/candidates/q3_summary.csv gets one row per candidate: tier and
the status of every checklist item.
"""
import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402

NOTES = Path("results/candidates/tier_notes.json")  # hand-written tier reasons, by candid
NOT_QUERIED = "not queried; the asteroid catalogue comparison is the item above"


class CacheOnlyClient(D.HttpClient):
    """Serves cached replies, never opens a connection, never deletes a reply."""

    def __init__(self, cache):
        super().__init__(cache=cache, session=object())

    def fetch(self, service, method, url, params=None, data=None, **_):
        body, meta = self.cache.get(service, self.identity(service, method, url, params, data))
        if body is None:
            raise LookupError(NOT_QUERIED if service in ("skybot", "mpchecker") else "not queried")
        return body, meta

    def forget(self, *_a, **_k):
        pass


def build_night(job):
    night, candids, a, nb5, trains, revision = job
    root, out_root = Path(a.root), Path(a.out_root)
    client = CacheOnlyClient(D.DiskCache(a.cache_dir))
    cands = [D.load_candidate(root, night, c, flashes_path=a.flashes) for c in candids]
    movers = D.night_movers(root, night, pd.DataFrame([{k: c["alert"].get(k) for k in D.MOVER_COLS} for c in cands]))
    labels = {} if movers is None else {int(r["candid"]): r for r in movers.to_dict("records")}
    nb15 = nb5[nb5["sep_arcsec"] <= D.NEIGHBOUR_RADIUS_MIN_AS]
    errors = []
    width = pd.read_parquet(root / "results/shape_main_flags.parquet", filters=[("candid", "in", candids)]).set_index("candid")
    moon = pd.read_csv(root / "results/candidates/neptune_moons.csv").query("sep_arcsec < 10").set_index("candid")
    notes = json.loads(NOTES.read_text()) if NOTES.exists() else {}
    for cand in cands:
        c, t0 = int(cand["candid"]), time.time()
        try:
            cand["flash"].update(b_min=float(width.at[c, "b_min"]), starlike=bool(width.at[c, "starlike"]))
            if c in moon.index:
                cand["flash"].update(horizons_moon=moon.at[c, "moon"], horizons_moon_sep_arcsec=float(moon.at[c, "sep_arcsec"]))
            if c in labels:
                cand["flash"].update({k: v for k, v in labels[c].items() if k.startswith("mover_")})
            out = out_root / str(c)
            ev = D.build_evidence(root, cand, client, nb5, nb15, D.image_coverage(root, cand), trains, out,
                                  tier_override=notes.get(str(c)))
            ev["git_revision"] = revision
            D.write_dossier(ev, out, time.time() - t0)
        except Exception as exc:
            errors.append((c, repr(exc)))
    return len(cands), errors


def summarise(a, rank):
    rows = []
    for r in rank.to_dict("records"):
        f = Path(a.out_root) / str(r["candid"]) / "dossier.json"
        if not f.exists():
            continue
        ev = json.loads(f.read_text())
        rows.append({**r, "ra": ev["summary"]["ra"], "dec": ev["summary"]["dec"], "tier": ev["tier"]["tier"], "n_train": ev["same_exposure_train"]["n_in_train"],
                     "explained_by": "+".join(ev["tier"]["explains_keys"] + ev["tier"]["likely_keys"]),
                     "patterns": "+".join(ev["tier"]["pattern_keys"]),
                     **{i["key"]: i["status"] for i in ev["checklist"]}})
    pd.DataFrame(rows).to_csv(Path(a.out_root) / "q3_summary.csv", index=False)
    print(f"summary: {len(rows)} dossiers", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=".")
    ap.add_argument("--ranking", default="results/candidates/q3_ranking.csv")
    ap.add_argument("--flashes", default="results/main_shadow_flashes.parquet")
    ap.add_argument("--cache-dir", default="data/dossier_cache")
    ap.add_argument("--out-root", default="results/candidates")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--top", type=int, default=None)
    ap.add_argument("--rebuild", action="store_true")
    a = ap.parse_args()
    rank = pd.read_csv(a.ranking, dtype={"night": str}).head(a.top)
    todo = rank if a.rebuild else rank[[not (Path(a.out_root) / str(c) / "dossier.json").exists() for c in rank["candid"]]]
    print(f"{len(rank)} candidates, {len(todo)} to build", flush=True)
    if len(todo):
        flashes = pd.read_parquet(a.flashes)
        flashes["night"] = flashes["night"].astype(str)
        nb_file = Path("data/q3_neighbours_5arcsec.parquet")
        full = pd.read_csv(a.ranking, dtype={"night": str})
        if not nb_file.exists():
            t0 = time.time()
            pos = flashes[flashes["candid"].isin(full["candid"])][["candid", "ra", "dec"]]
            nb = D.scan_neighbours(Path(a.root), pos, D.allowed_nights(Path(a.root), True), D.NEIGHBOUR_RADIUS_AS)
            nb.to_parquet(nb_file, index=False)
            print(f"neighbour scan: {len(nb)} rows, {time.time() - t0:.0f} s", flush=True)
        nb = pd.read_parquet(nb_file)
        trains = D.same_exposure_trains(flashes, todo["candid"].tolist())
        del flashes
        revision, t0, done, failed = D._git_revision(Path(a.root)), time.time(), 0, []
        # small jobs: a fault in one process loses little and progress stays visible
        jobs = [(n, g["candid"].iloc[i:i + 20].tolist()) for n, g in todo.groupby("night", sort=False) for i in range(0, len(g), 20)]
        work = [(n, c, a, nb[nb["target_candid"].isin(c)], {**trains, "labels": {k: trains["labels"][k] for k in c}}, revision)
                for n, c in jobs]
        # not ProcessPoolExecutor: with max_tasks_per_child it stalls once the workers are renewed
        with Pool(a.workers, maxtasksperchild=20) as pool:
            for i, (n, err) in enumerate(pool.imap_unordered(build_night, work), 1):
                done += n
                failed += err
                for e in err:
                    print("FAILED", *e, flush=True)
                if i % 10 == 0 or i == len(work):
                    print(f"{time.strftime('%F %T')} {done}/{len(todo)} built, failed {len(failed)}, "
                          f"{(time.time() - t0) / done:.2f} s each", flush=True)
    summarise(a, rank)


if __name__ == "__main__":
    main()
