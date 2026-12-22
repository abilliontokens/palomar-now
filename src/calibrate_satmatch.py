"""Calibrate satmatch d_x/d_a on Fink glint tracklets (tuning nights only).

Implements preregistration.md section 6 on the blind tuning split:

* Positive set: Fink ``/api/v1/tracklet`` rows grouped by tracklet id, for
  tuning nights (``blind.is_tuning``) from 2019-11 onward.  Each tracklet's
  alerts share one exposure jd; the exposure is taken as 30 s (ZTF standard)
  starting at that jd.
* For each tracklet, the best catalogued object is the mode of the per-flash
  best matches; its (d_x, d_a) are the medians over the tracklet's flashes.
* d_x, d_a thresholds: the smallest values (marginal 90th percentiles)
  matching 90% of tracklets that have any catalogued object within 0.5 deg
  (mode-object median d_x + d_a < 0.5 deg).
* False-match rate: repeat with all flash times shifted by +-1 h and +-2 h;
  fraction of tracklets matched at the chosen thresholds, per altitude class.

Usage (server)::

    nice -n 15 ionice -c3 .venv/bin/python src/calibrate_satmatch.py \
        --store data/tle_snapshots --out results/satmatch_calibration \
        --start 2019-11-01 --end 2021-07-25

Writes tracklets.csv, false_shifts.csv, summary.json in --out.  The TLE
snapshots must already exist (see tle_store build).  Nights are limited to
tuning nights; a night is skipped (logged) if its snapshot is missing.
"""
from __future__ import annotations

import argparse
import io
import json
import sys
from collections import Counter
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import blind  # noqa: E402
import satmatch  # noqa: E402
from tle_store import TLEStore  # noqa: E402

FINK_URL = "https://api.ztf.fink-portal.org/api/v1/tracklet"
EXPTIME_S = 30.0
ALT_CLASSES = [("LEO", -np.inf, 2000.0), ("MEO", 2000.0, 35000.0), ("GEO", 35000.0, np.inf)]


def alt_class(alt_km: float) -> str:
    for name, lo, hi in ALT_CLASSES:
        if lo <= alt_km < hi:
            return name
    return "?"


def fetch_tracklets(night_yyyymmdd: str, cache_dir: Path) -> pd.DataFrame:
    cache = Path(cache_dir) / f"tracklets_{night_yyyymmdd}.csv"
    if cache.exists():
        return pd.read_csv(cache)
    import requests

    d = f"{night_yyyymmdd[:4]}-{night_yyyymmdd[4:6]}-{night_yyyymmdd[6:]}"
    r = requests.get(
        FINK_URL,
        params={
            "date": d,
            "columns": "i:ra,i:dec,i:jd,d:tracklet",
            "output-format": "csv",
        },
        headers={"User-Agent": "palomar-now satmatch calibration (research)"},
        timeout=120,
    )
    r.raise_for_status()
    text = r.text.strip()
    cols = ["ra", "dec", "jd", "tracklet"]
    if not text or text == "[]":
        df = pd.DataFrame(columns=cols)
        Path(cache_dir).mkdir(parents=True, exist_ok=True)
        df.to_csv(cache, index=False)
        return df
    df = pd.read_csv(io.StringIO(text))
    df = df.rename(
        columns={"i:ra": "ra", "i:dec": "dec", "i:jd": "jd", "d:tracklet": "tracklet"}
    )
    if len(df):
        df = df[cols].dropna()
    Path(cache_dir).mkdir(parents=True, exist_ok=True)
    df.to_csv(cache, index=False)
    return df
_matchers: dict[str, satmatch.ExposureMatcher] = {}
_store: TLEStore | None = None


def get_matcher(jd_mid: float) -> satmatch.ExposureMatcher:
    from astropy.time import Time

    day = Time(float(jd_mid), format="jd", scale="utc").to_datetime().date().isoformat()
    m = _matchers.get(day)
    if m is None:
        m = satmatch.ExposureMatcher.from_store(_store, float(jd_mid))
        _matchers[day] = m
    return m


def match_tracklet(ra, dec, jd0: float, shift_s: float = 0.0) -> dict | None:
    """Best object for one tracklet; medians of its dx/da over flashes."""
    jd_start = float(jd0) + shift_s / 86400.0
    jd_mid = jd_start + 0.5 * EXPTIME_S / 86400.0
    try:
        matcher = get_matcher(jd_mid)
    except FileNotFoundError:
        return None
    out = matcher.match(jd_start, EXPTIME_S, ra, dec)
    ok = out[out.norad_id > 0]
    if len(ok) == 0:
        return {"norad_mode": -1, "dx_med_deg": np.nan, "da_med_deg": np.nan,
                "altitude_km": np.nan, "alt_class": "none", "tle_age_days": np.nan,
                "n_flashes": len(ra), "n_matched_flashes": 0}
    mode_norad, _ = Counter(ok.norad_id.astype(int)).most_common(1)[0]
    j = int(matcher.norad_ids.tolist().index(int(mode_norad)))
    times = jd_start + np.array([0.0, 0.5 * EXPTIME_S, EXPTIME_S]) / 86400.0
    tr = satmatch.propagate_tracks(matcher.satrec_array, matcher.norad_ids, times)
    fu = satmatch.radec_to_unit(np.asarray(ra), np.asarray(dec))
    dx, da = satmatch.object_track_distances(fu, tr.unit[j])
    # altitude / age from the mode object's own rows in `out` if present
    sub = out[out.norad_id == mode_norad]
    alt = float(sub.altitude_km.median()) if len(sub) else float(
        np.median(np.linalg.norm(tr.geo_r_km[j], axis=1) - 6371.0)
    )
    age = float(jd_mid - matcher.tle_epoch_jd[j])
    return {
        "norad_mode": int(mode_norad),
        "dx_med_deg": float(np.median(dx)),
        "da_med_deg": float(np.median(da)),
        "dx_min_deg": float(np.min(dx)),
        "altitude_km": alt,
        "alt_class": alt_class(alt),
        "tle_age_days": age,
        "n_flashes": len(ra),
        "n_matched_flashes": int(len(sub)),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--store", default="data/tle_snapshots")
    ap.add_argument("--out", default="results/satmatch_calibration")
    ap.add_argument("--fink-cache", default="data/fink_tracklets")
    ap.add_argument("--start", default="2019-11-01")
    ap.add_argument("--end", default="2021-07-25")
    ap.add_argument("--nights", default="", help="comma list YYYYMMDD (default: all tuning nights in range)")
    ap.add_argument("--skip-main", action="store_true", help="reuse existing tracklets.csv; only run shifts")
    args = ap.parse_args(argv)

    global _store
    _store = TLEStore(Path(args.store))
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.nights:
        nights = [s.strip() for s in args.nights.split(",") if s.strip()]
    else:
        nights = []
        d = date.fromisoformat(args.start)
        end = date.fromisoformat(args.end)
        while d <= end:
            s = d.strftime("%Y%m%d")
            if blind.is_tuning(s):
                nights.append(s)
            d += timedelta(days=1)
    print(f"tuning nights: {len(nights)}", flush=True)

    rows = []
    if args.skip_main and (out_dir / "tracklets.csv").exists():
        tk = pd.read_csv(out_dir / "tracklets.csv")
        print(f"skip-main: loaded {len(tk)} tracklets from existing tracklets.csv", flush=True)
    else:
        tk = None
    for night in ([] if tk is not None else nights):
        if not blind.is_tuning(night):
            raise SystemExit(f"night {night} is not a tuning night; refusing (blind rule)")
        try:
            df = fetch_tracklets(night, Path(args.fink_cache))
        except Exception as e:  # noqa: BLE001
            print(f"{night}: Fink fetch failed: {e}", flush=True)
            continue
        if len(df) == 0:
            print(f"{night}: no tracklets", flush=True)
            continue
        for tid, g in df.groupby("tracklet"):
            rec = match_tracklet(g.ra.values, g.dec.values, float(g.jd.min()))
            if rec is None:
                print(f"{night} {tid}: no TLE snapshot, skipped", flush=True)
                continue
            rec.update({"night": night, "tracklet": tid, "jd": float(g.jd.min())})
            rows.append(rec)
        print(f"{night}: {df.tracklet.nunique()} tracklets -> {len(rows)} cumulative", flush=True)

    if tk is None:
        tk = pd.DataFrame(rows)
        tk.to_csv(out_dir / "tracklets.csv", index=False)
    have = tk[(tk.dx_med_deg + tk.da_med_deg) < 0.5].copy()
    dx90 = float(have.dx_med_deg.quantile(0.90)) if len(have) else np.nan
    da90 = float(have.da_med_deg.quantile(0.90)) if len(have) else np.nan
    matched = have[(have.dx_med_deg <= dx90) & (have.da_med_deg <= da90)]
    print(f"tracklets with object within 0.5 deg: {len(have)}/{len(tk)}")
    print(f"d_x90={dx90:.6f} deg ({dx90*3600:.1f} arcsec), d_a90={da90:.6f} deg ({da90*3600:.1f} arcsec)")
    print(f"joint match rate at thresholds: {len(matched)}/{len(have)}")

    # False-match rates under time shifts.
    shift_rows = []
    by_tid = {}
    for night in nights:
        df = fetch_tracklets(night, Path(args.fink_cache))
        if len(df) == 0:
            continue
        for tid, g in df.groupby("tracklet"):
            by_tid[(night, tid)] = (g.ra.values, g.dec.values, float(g.jd.min()))
    for shift_h in (-2.0, -1.0, 1.0, 2.0):
        n_match = 0
        n = 0
        per_class = Counter()
        per_class_n = Counter()
        for (night, tid), (ra, dec, jd0) in by_tid.items():
            rec = match_tracklet(ra, dec, jd0, shift_s=shift_h * 3600.0)
            if rec is None or rec["norad_mode"] < 0 or not np.isfinite(rec["dx_med_deg"]):
                continue
            n += 1
            is_m = rec["dx_med_deg"] <= dx90 and rec["da_med_deg"] <= da90
            per_class_n[rec["alt_class"]] += 1
            if is_m:
                n_match += 1
                per_class[rec["alt_class"]] += 1
        shift_rows.append(
            {
                "shift_h": shift_h,
                "n_tracklets_with_object": n,
                "n_false_matched": n_match,
                "false_rate": (n_match / n) if n else np.nan,
                **{f"false_rate_{c}": (per_class[c] / per_class_n[c] if per_class_n[c] else np.nan) for c, _, _ in ALT_CLASSES},
                **{f"n_{c}": int(per_class_n[c]) for c, _, _ in ALT_CLASSES},
            }
        )
        print(shift_rows[-1], flush=True)
    pd.DataFrame(shift_rows).to_csv(out_dir / "false_shifts.csv", index=False)

    summary = {
        "n_tuning_nights": len(nights),
        "n_tracklets": int(len(tk)),
        "n_with_object_within_0p5deg": int(len(have)),
        "d_x90_deg": dx90,
        "d_a90_deg": da90,
        "d_x90_arcsec": dx90 * 3600,
        "d_a90_arcsec": da90 * 3600,
        "joint_matched": int(len(matched)),
        "joint_rate": float(len(matched) / len(have)) if len(have) else None,
        "alt_class_counts_matched": matched.alt_class.value_counts().to_dict() if len(matched) else {},
        "alt_class_counts_within0p5": have.alt_class.value_counts().to_dict() if len(have) else {},
        "tle_age_days_matched_quantiles": {
            str(q): float(matched.tle_age_days.quantile(q)) for q in (0.5, 0.9, 0.99)
        } if len(matched) else {},
        "false_shifts": shift_rows,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
