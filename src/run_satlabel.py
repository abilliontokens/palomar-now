"""Satellite labelling of C1-C7 survivors (preregistration section 6,
Amendment 1 thresholds), per night, resumable.

For each primary tuning night (same selection as run_shadow_test.py):
apply C1-C7 (cuts.py, C2 counts over the selected nights), group the
survivors by exposure (alert ``jd`` = exposure start; exptime from the
IRSA image row), and match each exposure against catalogued objects
with satmatch.py. A survivor is a satellite match when its best object
satisfies, for the object's altitude class (LEO <2000 km, MEO
2000-35000 km, GEO >=35000 km):

    d_x <= {GEO 7.6", MEO 31.8", LEO 88.1"}
    d_a <= {GEO 49",  MEO 82",   LEO 580"}
    TLE age at mid-exposure <= 14 days

TLE handling: tle_store daily snapshots on the server
(``data/tle_snapshots/``). The ExposureMatcher is cached per 12-hour
JD block within a worker and built as-of the block start (last TLE
epoch <= block start <= mid-exposure, age <=14 d at block start; the
<=14 d rule is then re-applied per flash at mid-exposure). Exact
per-exposure as-of matchers changed the calibration quantiles by
<=0.3 points (docs/satmatch_calibration.md); block caching keeps every
epoch <= mid-exposure at the cost of <=12 h extra TLE age.

Output: ``<root>/results/satlabels/<night>.parquet`` with columns
candid, jd, pid, satellite_match, norad_id, sat_class, altitude_km,
d_x_arcsec, d_a_arcsec, tle_age_days. Existing files are skipped
(resumable) unless --overwrite. Downstream, run_shadow_test.py merges
``satellite_match``/``sat_class`` by candid before cuts.label_groups
(priority train > satellite > asteroid > star > unexplained).

Blind rule: tuning nights only unless --open-main.

Usage (server, repo src on path)::

    nice -n 15 ionice -c3 .venv/bin/python src/run_satlabel.py \
        --root . --workers 8
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

import blind  # noqa: E402
import cuts  # noqa: E402

# Amendment 1 thresholds (arcsec), by altitude class of the matched object.
DX_MAX_ARCSEC = {"GEO": 7.6, "MEO": 31.8, "LEO": 88.1}
DA_MAX_ARCSEC = {"GEO": 49.0, "MEO": 82.0, "LEO": 580.0}
MAX_TLE_AGE_DAYS = 14.0


def alt_class(alt_km: float) -> str:
    if not np.isfinite(alt_km):
        return "none"
    if alt_km < 2000.0:
        return "LEO"
    if alt_km < 35000.0:
        return "MEO"
    return "GEO"


# --- worker globals (set by initializer; fork inherits) -------------------
_G: dict = {}


def _init_worker(root: str, neigh: dict, tle_dir: str, out_dir: str, overwrite: bool, shift_hours: float = 0.0) -> None:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _G["root"] = Path(root)
    _G["neigh"] = neigh
    _G["tle_dir"] = tle_dir
    _G["out_dir"] = Path(out_dir)
    _G["overwrite"] = overwrite
    _G["shift_hours"] = float(shift_hours)
    _G["store"] = None
    _G["matchers"] = {}


def _matcher(jd_mid: float):
    import satmatch
    from tle_store import TLEStore

    if _G["store"] is None:
        _G["store"] = TLEStore(Path(_G["tle_dir"]))
    block = np.floor(float(jd_mid) * 2.0) / 2.0  # 12h JD block start <= jd_mid
    cache = _G["matchers"]
    if block not in cache:
        if len(cache) >= 6:
            cache.pop(next(iter(cache)))
        cache[block] = satmatch.ExposureMatcher.from_store(_G["store"], block)
    return cache[block]


def _fast_match(matcher, jd_start, exptime_s, ra_deg, dec_deg, preselect_deg: float = 1.0):
    """satmatch.match_exposure with a conservative object preselection.

    Identical results (verified against matcher.match): propagate all
    objects once, keep only those whose track mid-point lies within
    preselect_deg + max(segment lengths) + 0.5 deg of some flash (a
    triangle-inequality superset of 'closest point within preselect'),
    then run the same segment_distances/best-match logic on the subset.
    Cuts the (flashes x objects) segment work by ~100x; propagation
    (SGP4 + frames) is unchanged.
    """
    import satmatch

    ra_deg = np.atleast_1d(np.asarray(ra_deg, dtype=float))
    dec_deg = np.atleast_1d(np.asarray(dec_deg, dtype=float))
    times = float(jd_start) + np.array([0.0, 0.5 * exptime_s, exptime_s]) / 86400.0
    track = satmatch.propagate_tracks(matcher.satrec_array, matcher.norad_ids, times)
    fu = satmatch.radec_to_unit(ra_deg, dec_deg)
    a, m_, b = track.unit[:, 0], track.unit[:, 1], track.unit[:, 2]

    def _ang(u, v):
        return np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", u, v), -1.0, 1.0)))

    seglen = np.maximum(_ang(a, m_), _ang(m_, b))
    with np.errstate(invalid="ignore"):
        angmin = np.degrees(np.arccos(np.clip((fu @ m_.T).max(axis=0), -1.0, 1.0)))
    keep = np.where(np.isfinite(angmin) & (angmin <= preselect_deg + seglen + 0.5))[0]
    empty = pd.DataFrame({"flash_index": range(len(ra_deg)), "norad_id": -1,
                          "satrec_index": -1, "d_x_deg": np.nan, "d_a_deg": np.nan,
                          "range_km": np.nan, "tle_age_days": np.nan, "altitude_km": np.nan})
    if len(keep) == 0:
        return empty
    dx, da, frac, angc = satmatch.segment_distances(fu, track.unit[keep])
    score = dx + da
    score = np.where(np.isfinite(score) & (angc <= preselect_deg), score, np.inf)
    best = np.argmin(score, axis=1)
    rows = []
    mid_jd = float(times[1])
    epochs = matcher.tle_epoch_jd[keep]
    for fi in range(len(ra_deg)):
        j = int(best[fi])
        if not np.isfinite(score[fi, j]):
            rows.append({"flash_index": fi, "norad_id": -1, "satrec_index": -1,
                         "d_x_deg": np.nan, "d_a_deg": np.nan, "range_km": np.nan,
                         "tle_age_days": np.nan, "altitude_km": np.nan})
            continue
        fr = float(frac[fi, j]) * 2.0
        i0 = int(min(max(int(np.floor(fr)), 0), 1))
        w = min(max(fr - i0, 0.0), 1.0)
        gj = int(keep[j])
        r_geo = (1 - w) * track.geo_r_km[gj, i0] + w * track.geo_r_km[gj, i0 + 1]
        rngv = (1 - w) * track.range_km[gj, i0] + w * track.range_km[gj, i0 + 1]
        rows.append({"flash_index": fi, "norad_id": int(matcher.norad_ids[gj]),
                     "satrec_index": gj, "d_x_deg": float(dx[fi, j]),
                     "d_a_deg": float(da[fi, j]), "range_km": float(rngv),
                     "tle_age_days": float(mid_jd - epochs[j]),
                     "altitude_km": float(np.linalg.norm(r_geo) - 6371.0)})
    return pd.DataFrame(rows)


def _irsa_exptime(root: Path, night: str) -> pd.DataFrame:
    import pyarrow.parquet as pq

    from run_shadow_test import irsa_path

    path = irsa_path(root, night)
    if not path.exists():
        return pd.DataFrame(columns=["pid", "exptime"])
    return pq.read_table(path, columns=["pid", "exptime"]).to_pandas()


def label_night(night: str) -> dict:
    import pyarrow.parquet as pq

    root: Path = _G["root"]
    out_dir: Path = _G["out_dir"]
    out_path = out_dir / f"{night}.parquet"
    if out_path.exists() and not _G.get("overwrite"):
        return {"night": night, "status": "skipped", "survivors": 0, "matched": 0}
    import diskguard

    diskguard.wait_for_memory()
    t0 = time.time()
    alerts = root / "data" / "alerts"
    path = alerts / night / "oneoff.parquet"
    if not path.exists():
        df = pd.DataFrame()
        survivors = df
    else:
        df = pq.read_table(path).to_pandas()
        irsa = cuts._irsa_for_night(root, night)
        survivors, _flow = cuts.apply_cuts(
            df, irsa=irsa, night=night, neighbour_count=_G["neigh"])
    if len(survivors) == 0:
        out = pd.DataFrame(columns=["candid", "jd", "pid", "satellite_match",
                                    "norad_id", "sat_class", "altitude_km",
                                    "d_x_arcsec", "d_a_arcsec", "tle_age_days"])
        matched = 0
        n_surv = 0
    else:
        exptime_by_pid = {}
        irsa_ex = _irsa_exptime(root, night)
        if len(irsa_ex):
            exptime_by_pid = dict(zip(irsa_ex["pid"].to_numpy(),
                                      irsa_ex["exptime"].to_numpy(dtype=float)))
        recs = []
        for jd_start, grp in survivors.groupby("jd", sort=False):
            exptimes = [exptime_by_pid.get(p, np.nan) for p in grp["pid"].to_numpy()]
            exptime_s = float(np.nanmedian(exptimes)) if np.isfinite(exptimes).any() else 30.0
            if not np.isfinite(exptime_s) or exptime_s <= 0:
                exptime_s = 30.0
            jd_start_s = float(jd_start) + float(_G.get("shift_hours", 0.0)) / 24.0
            jd_mid = jd_start_s + exptime_s / 2.0 / 86400.0
            try:
                matcher = _matcher(jd_mid)
                m = _fast_match(matcher, jd_start_s, exptime_s,
                                  grp["ra"].to_numpy(dtype=float),
                                  grp["dec"].to_numpy(dtype=float))
            except Exception as exc:  # keep night resumable/output complete
                m = pd.DataFrame({"flash_index": range(len(grp)), "norad_id": -1,
                                  "d_x_deg": np.nan, "d_a_deg": np.nan,
                                  "altitude_km": np.nan, "tle_age_days": np.nan})
                print(f"{night} jd={jd_start}: matcher failed ({exc!r})", flush=True)
            m = m.sort_values("flash_index")
            dx_as = m["d_x_deg"].to_numpy(dtype=float) * 3600.0
            da_as = m["d_a_deg"].to_numpy(dtype=float) * 3600.0
            alt = m["altitude_km"].to_numpy(dtype=float)
            age = m["tle_age_days"].to_numpy(dtype=float)
            norad = m["norad_id"].to_numpy(dtype=np.int64)
            classes = np.array([alt_class(a) for a in alt], dtype=object)
            is_match = np.zeros(len(grp), dtype=bool)
            for cls in ("LEO", "MEO", "GEO"):
                sel = (classes == cls) & (norad >= 0)
                is_match |= (sel & (dx_as <= DX_MAX_ARCSEC[cls])
                             & (da_as <= DA_MAX_ARCSEC[cls])
                             & (age >= 0.0) & (age <= MAX_TLE_AGE_DAYS))
            recs.append(pd.DataFrame({
                "candid": grp["candid"].to_numpy(),
                "jd": grp["jd"].to_numpy(dtype=float),
                "pid": grp["pid"].to_numpy(),
                "satellite_match": is_match,
                "norad_id": np.where(is_match, norad, -1),
                "sat_class": np.where(is_match, classes, "none"),
                "altitude_km": np.where(is_match, alt, np.nan),
                "d_x_arcsec": np.where(is_match, dx_as, np.nan),
                "d_a_arcsec": np.where(is_match, da_as, np.nan),
                "tle_age_days": np.where(is_match, age, np.nan),
            }))
        out = pd.concat(recs, ignore_index=True) if recs else survivors.iloc[0:0].copy()
        matched = int(out["satellite_match"].sum()) if len(out) else 0
        n_surv = int(len(out))
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(".tmp.parquet")
    out.to_parquet(tmp, index=False)
    os.replace(tmp, out_path)
    return {"night": night, "status": "done", "survivors": n_surv,
            "matched": matched, "seconds": round(time.time() - t0, 1)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=".")
    ap.add_argument("--nights", nargs="*", default=None)
    ap.add_argument("--out-dir", default=None, help="default <root>/results/satlabels")
    ap.add_argument("--tle-dir", default=None, help="default <root>/data/tle_snapshots")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--open-main", action="store_true",
                    help="allow main-sample nights (only after the freeze)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--shift-hours", type=float, default=0.0,
                    help="shift exposure times by this many hours for the matcher only "
                         "(chance-coincidence measurement; positions unchanged)")
    args = ap.parse_args(argv)

    from run_shadow_test import select_primary_nights

    root = Path(args.root)
    primary, skipped = select_primary_nights(root, args.nights, args.open_main)
    print(f"primary nights: {len(primary)} (skipped truncated={len(skipped['truncated'])} "
          f"no_irsa={len(skipped['no_irsa'])} no_pids={len(skipped['no_pids'])})", flush=True)
    if not primary:
        raise SystemExit("no primary nights selected")
    out_dir = Path(args.out_dir) if args.out_dir else root / "results" / "satlabels"
    tle_dir = str(Path(args.tle_dir) if args.tle_dir else root / "data" / "tle_snapshots")

    alerts = root / "data" / "alerts"
    paths = [alerts / n / "oneoff.parquet" for n in primary
             if (alerts / n / "oneoff.parquet").exists()]
    print(f"C2 neighbour pass over {len(paths)} files"
          + ("" if args.open_main else " (tuning only: C2 INCOMPLETE)"), flush=True)
    neigh = cuts.neighbour_counts_for_files(paths)
    # Per-night neighbour subsets (see _label_night_entry): parent keeps the
    # full counts Series; workers receive only their night's candids.
    import pyarrow.parquet as _pq
    def _subset(night):
        f = alerts / night / "oneoff.parquet"
        if not f.exists():
            return {}
        cand = _pq.read_table(f, columns=["candid"]).column(0).to_pylist()
        return neigh.reindex(cand).dropna().to_dict()
    todo = [n for n in primary
            if args.overwrite or not (out_dir / f"{n}.parquet").exists()]
    tasks = [(n, _subset(n)) for n in todo]
    print(f"nights to label: {len(todo)} of {len(primary)}", flush=True)
    if not todo:
        return 0

    import multiprocessing as mp

    ctx = mp.get_context("fork")
    results = []
    t0 = time.time()
    with ctx.Pool(processes=max(1, args.workers), maxtasksperchild=4,
                  initializer=_init_worker,
                  initargs=(str(root), {}, tle_dir, str(out_dir), bool(args.overwrite), float(args.shift_hours))) as pool:
        for res in pool.imap_unordered(_label_night_entry, tasks):
            results.append(res)
            print(res, flush=True)
    tot_s = sum(r.get("survivors", 0) for r in results)
    tot_m = sum(r.get("matched", 0) for r in results)
    print(f"done {len(results)} nights: survivors={tot_s} matched={tot_m} "
          f"frac={tot_m / tot_s if tot_s else 0:.4f} in {time.time() - t0:.0f}s "
          f"-> {out_dir}", flush=True)
    return 0


def _label_night_entry(arg) -> dict:
    # arg is (night, per-night neighbour-count subset) built in main();
    # passing the full-survey dict to every worker COW-copies several GB
    # per worker and blows the systemd scope cap. Subsets are ~1e4 entries.
    if isinstance(arg, tuple):
        night, subset = arg
        _G["neigh"] = subset
    else:
        night = arg
    return label_night(night)


if __name__ == "__main__":
    raise SystemExit(main())
