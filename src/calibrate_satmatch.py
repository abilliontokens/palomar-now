"""Calibrate satmatch d_x/d_a on Fink glint tracklets (tuning nights only).

Implements preregistration.md section 6 on the blind tuning split:

* Positive set: Fink ``/api/v1/tracklet`` rows grouped by tracklet id, for
  tuning nights (``blind.is_tuning``) from 2019-11 onward.  Each tracklet's
  alerts share one exposure jd; the exposure is taken as 30 s (ZTF standard)
  starting at that jd.
* Best catalogued object per tracklet: the object minimising the *median*
  (d_x + d_a) over the tracklet's flashes, chosen jointly over all objects.
  (Per-flash argmin + mode voting is NOT used: for fast LEO tracklets every
  single flash is matched perfectly by many spurious long tracks, so the
  mode is arbitrary; see docs/satmatch_calibration.md.)
* Per-flash d_x/d_a are computed against that object's finely sampled
  track (1 s steps over the exposure) and saved to perflash.csv.
* Thresholds: per-altitude-class 90th percentiles of per-flash d_x and d_a
  over flashes of tracklets whose best-object median d_x+d_a < 0.5 deg.
* False-match rates: repeat with all flash times shifted by +-1 h and
  +-2 h, at the recommended per-class thresholds, both at tracklet level
  (joint best object, class = that object's) and per-flash level
  (per-flash best match via ExposureMatcher.match, class = matched
  object's).

Usage (server)::

    nice -n 15 ionice -c3 .venv/bin/python src/calibrate_satmatch.py \
        --store data/tle_snapshots --out results/satmatch_calibration \
        --start 2019-11-01 --end 2021-07-25

Writes tracklets.csv, perflash.csv, false_shifts.csv, summary.json in
--out.  The TLE snapshots must already exist (see tle_store build).
"""
from __future__ import annotations

import argparse
import io
import functools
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
FINE_STEP_S = 1.0
ALT_CLASSES = [("LEO", -np.inf, 2000.0), ("MEO", 2000.0, 35000.0), ("GEO", 35000.0, np.inf)]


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
    Path(cache_dir).mkdir(parents=True, exist_ok=True)
    if not text or text == "[]":
        df = pd.DataFrame(columns=cols)
        df.to_csv(cache, index=False)
        return df
    df = pd.read_csv(io.StringIO(text))
    df = df.rename(
        columns={"i:ra": "ra", "i:dec": "dec", "i:jd": "jd", "d:tracklet": "tracklet"}
    )
    if len(df):
        df = df[cols].dropna()
    df.to_csv(cache, index=False)
    return df


def alt_class(alt_km: float) -> str:
    for name, lo, hi in ALT_CLASSES:
        if lo <= alt_km < hi:
            return name
    return "?"


_store: TLEStore | None = None


@functools.lru_cache(maxsize=2)
def get_matcher(jd_mid: float) -> satmatch.ExposureMatcher:
    """Matcher with the TLE set as of exactly this exposure's mid time.

    Keyed by the exposure time, not the calendar day: preregistration section 6
    requires TLE epochs before mid-exposure.  The small cache serves tracklets
    sharing one exposure.
    """
    return satmatch.ExposureMatcher.from_store(_store, jd_mid)


def match_tracklet(ra, dec, jd0: float, shift_s: float = 0.0):
    """Joint best object for one tracklet + per-flash fine-track distances.

    Returns (record_dict, perflash_arrays or None).  record carries medians
    over flashes to the best object; perflash arrays are (dx, da) per flash.
    """
    jd_start = float(jd0) + shift_s / 86400.0
    jd_mid = jd_start + 0.5 * EXPTIME_S / 86400.0
    try:
        matcher = get_matcher(jd_mid)
    except FileNotFoundError:
        return None, None
    fu = satmatch.radec_to_unit(np.asarray(ra, dtype=float), np.asarray(dec, dtype=float))
    times3 = jd_start + np.array([0.0, 0.5 * EXPTIME_S, EXPTIME_S]) / 86400.0
    tr = satmatch.propagate_tracks(matcher.satrec_array, matcher.norad_ids, times3)
    dxm, dam, _, _ = satmatch.segment_distances(fu, tr.unit)
    med = np.nanmedian(dxm + dam, axis=0)
    if not np.any(np.isfinite(med)):
        return ({"norad_mode": -1, "dx_med_deg": np.nan, "da_med_deg": np.nan,
                 "altitude_km": np.nan, "alt_class": "none", "tle_age_days": np.nan,
                 "n_flashes": len(ra)}, None)
    j = int(np.nanargmin(med))
    # fine track for the best object only
    fine_times = jd_start + np.arange(0.0, EXPTIME_S + 1e-9, FINE_STEP_S) / 86400.0
    fine_unit = matcher.track_fine(j, fine_times)
    dx_f, da_f, _, _ = satmatch.polyline_distances(fu, fine_unit)
    alt = float(np.linalg.norm(tr.geo_r_km[j, 1]) - 6371.0)
    rec = {
        "norad_mode": int(matcher.norad_ids[j]),
        "dx_med_deg": float(np.median(dx_f)),
        "da_med_deg": float(np.median(da_f)),
        "dx_min_deg": float(np.min(dx_f)),
        "altitude_km": alt,
        "alt_class": alt_class(alt),
        "tle_age_days": float(jd_mid - matcher.tle_epoch_jd[j]),
        "n_flashes": len(ra),
    }
    return rec, (dx_f, da_f, alt)


def perflash_eval_multi(matcher, jd_start, ra, dec, sets):
    """Per-flash best-match pass/fail for several threshold sets at once.

    sets: {name: {class: (dx_t, da_t)}}.  Returns {name: (n, n_pass, per_n, per_pass)}.
    """
    out = matcher.match(jd_start, EXPTIME_S, ra, dec)
    res = {name: [0, 0, Counter(), Counter()] for name in sets}
    for r in out.itertuples(index=False):
        if int(r.norad_id) < 0 or not np.isfinite(r.d_x_deg):
            continue
        c = alt_class(float(r.altitude_km))
        for name, thr in sets.items():
            if c not in thr:
                continue
            dx_t, da_t = thr[c]
            e = res[name]
            e[0] += 1
            e[2][c] += 1
            if float(r.d_x_deg) <= dx_t and float(r.d_a_deg) <= da_t:
                e[1] += 1
                e[3][c] += 1
    return {name: (v[0], v[1], v[2], v[3]) for name, v in res.items()}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--store", default="data/tle_snapshots")
    ap.add_argument("--out", default="results/satmatch_calibration")
    ap.add_argument("--fink-cache", default="data/fink_tracklets")
    ap.add_argument("--start", default="2019-11-01")
    ap.add_argument("--end", default="2021-07-25")
    ap.add_argument("--nights", default="", help="comma list YYYYMMDD (default: all tuning nights in range)")
    ap.add_argument("--skip-main", action="store_true", help="reuse existing tracklets/perflash CSVs; only run shifts")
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
    for night in nights:
        if not blind.is_tuning(night):
            raise SystemExit(f"night {night} is not a tuning night; refusing (blind rule)")
    print(f"tuning nights: {len(nights)}", flush=True)

    rows = []
    pf_rows = []
    by_tid = {}
    skip_main = args.skip_main and (out_dir / "tracklets.csv").exists() and (out_dir / "perflash.csv").exists()
    for night in nights:
        try:
            df = fetch_tracklets(night, Path(args.fink_cache))
        except Exception as e:  # noqa: BLE001
            print(f"{night}: Fink fetch failed: {e}", flush=True)
            continue
        if len(df) == 0:
            print(f"{night}: no tracklets", flush=True)
            continue
        for tid, g in df.groupby("tracklet"):
            by_tid[(night, tid)] = (g.ra.values, g.dec.values, float(g.jd.min()))
            if skip_main:
                continue
            rec, pf = match_tracklet(g.ra.values, g.dec.values, float(g.jd.min()))
            if rec is None:
                print(f"{night} {tid}: no TLE snapshot, skipped", flush=True)
                continue
            rec.update({"night": night, "tracklet": tid, "jd": float(g.jd.min())})
            rows.append(rec)
            if pf is not None:
                dx_f, da_f, alt = pf
                for i in range(len(dx_f)):
                    pf_rows.append({
                        "night": night, "tracklet": tid, "flash_index": i,
                        "norad_best": rec["norad_mode"], "dx_deg": float(dx_f[i]),
                        "da_deg": float(da_f[i]), "alt_class": rec["alt_class"],
                        "altitude_km": alt, "tle_age_days": rec["tle_age_days"],
                    })
        print(f"{night}: {df.tracklet.nunique()} tracklets -> {len(rows)} cumulative", flush=True)

    if skip_main:
        tk = pd.read_csv(out_dir / "tracklets.csv")
        pf = pd.read_csv(out_dir / "perflash.csv")
        print(f"skip-main: loaded {len(tk)} tracklets, {len(pf)} flashes", flush=True)
    else:
        tk = pd.DataFrame(rows)
        pf = pd.DataFrame(pf_rows)
        tk.to_csv(out_dir / "tracklets.csv", index=False)
        pf.to_csv(out_dir / "perflash.csv", index=False)

    have_tk = tk[(tk.dx_med_deg + tk.da_med_deg) < 0.5]
    have_keys = set(zip(have_tk.night.astype(str).str.zfill(8), have_tk.tracklet))
    have_pf = pf[[(str(n).zfill(8), t) in have_keys for n, t in zip(pf.night, pf.tracklet)]]

    thresholds = {}
    per_class_q = {}
    for cname, _, _ in ALT_CLASSES:
        g = have_pf[have_pf.alt_class == cname]
        if len(g) == 0:
            continue
        q = {}
        for col in ("dx_deg", "da_deg"):
            q[col] = {str(p): float(g[col].quantile(p)) for p in (0.5, 0.9, 0.99)}
        per_class_q[cname] = {"n_flashes": int(len(g)), **q}
        thresholds[cname] = (q["dx_deg"]["0.9"], q["da_deg"]["0.9"])
    print("per-class per-flash quantiles (deg):", json.dumps(per_class_q, indent=1), flush=True)
    print("recommended thresholds (per class):", thresholds, flush=True)
    # Secure subset: tracklets whose best object is plausibly the true one
    # (median dx+da < 0.05 deg).  The literal 0.5-deg have-set is contaminated
    # for LEO by unmatched tracklets whose nearest catalogued track is
    # 0.1-0.5 deg away by chance (see docs/satmatch_calibration.md).
    secure_tk = have_tk[(have_tk.dx_med_deg + have_tk.da_med_deg) < 0.05]
    secure_keys = set(zip(secure_tk.night.astype(str).str.zfill(8), secure_tk.tracklet))
    secure_pf = pf[[(str(n).zfill(8), t) in secure_keys for n, t in zip(pf.night, pf.tracklet)]]
    thresholds_secure = {}
    per_class_q_secure = {}
    for cname, _, _ in ALT_CLASSES:
        g = secure_pf[secure_pf.alt_class == cname]
        if len(g) == 0:
            continue
        q = {}
        for col in ("dx_deg", "da_deg"):
            q[col] = {str(p): float(g[col].quantile(p)) for p in (0.5, 0.9, 0.99)}
        per_class_q_secure[cname] = {"n_flashes": int(len(g)), "n_tracklets": int((secure_tk.alt_class == cname).sum()), **q}
        thresholds_secure[cname] = (q["dx_deg"]["0.9"], q["da_deg"]["0.9"])
    print("secure-subset thresholds:", thresholds_secure, flush=True)
    thresholds_da99 = {c: (thresholds_secure[c][0], per_class_q_secure[c]["da_deg"]["0.99"]) for c in thresholds_secure}
    thr_sets = {"literal": thresholds, "secure": thresholds_secure, "secure_da99": thresholds_da99}
    completeness = {}
    for cname, (dx90, _da90) in thresholds_secure.items():
        g = secure_pf[secure_pf.alt_class == cname]
        gt = secure_tk[secure_tk.alt_class == cname]
        da99 = thresholds_da99[cname][1]
        completeness[cname] = {
            "perflash_da0": float(((g.dx_deg <= dx90) & (g.da_deg <= 0.0)).mean()),
            "perflash_da99": float(((g.dx_deg <= dx90) & (g.da_deg <= da99)).mean()),
            "tracklet_da0": [int(((gt.dx_med_deg <= dx90) & (gt.da_med_deg <= 0.0)).sum()), int(len(gt))],
            "tracklet_da99": [int(((gt.dx_med_deg <= dx90) & (gt.da_med_deg <= da99)).sum()), int(len(gt))],
        }
    print("secure completeness:", completeness, flush=True)

    # tracklet-level recall at per-class thresholds (have-set)
    def tk_pass(r):
        t = thresholds.get(r.alt_class)
        return bool(t) and r.dx_med_deg <= t[0] and r.da_med_deg <= t[1]

    have_tk = have_tk.copy()
    have_tk["pass"] = [tk_pass(r) for r in have_tk.itertuples(index=False)]
    print(f"tracklet recall at per-class thresholds: {int(have_tk['pass'].sum())}/{len(have_tk)}", flush=True)
    print(have_tk.groupby("alt_class")["pass"].agg(["sum", "count"]).to_dict(), flush=True)

    # False-match rates under time shifts, at both threshold sets.
    shift_rows = []
    for shift_h in (-2.0, -1.0, 1.0, 2.0):
        shift_s = shift_h * 3600.0
        # per set: tk counters and pf counters
        agg = {name: {"tk_n": 0, "tk_pass": 0, "tk_per_n": Counter(), "tk_per": Counter(),
                      "pf_n": 0, "pf_pass": 0, "pf_per_n": Counter(), "pf_per": Counter()}
               for name in thr_sets}
        for (night, tid), (ra, dec, jd0) in by_tid.items():
            rec, _ = match_tracklet(ra, dec, jd0, shift_s=shift_s)
            if rec is None or rec["norad_mode"] < 0 or not np.isfinite(rec["dx_med_deg"]):
                continue
            for name, thr in thr_sets.items():
                a = agg[name]
                a["tk_n"] += 1
                a["tk_per_n"][rec["alt_class"]] += 1
                t = thr.get(rec["alt_class"])
                if t and rec["dx_med_deg"] <= t[0] and rec["da_med_deg"] <= t[1]:
                    a["tk_pass"] += 1
                    a["tk_per"][rec["alt_class"]] += 1
            try:
                matcher = get_matcher(jd0 + shift_s / 86400.0 + 0.5 * EXPTIME_S / 86400.0)
            except FileNotFoundError:
                continue
            res = perflash_eval_multi(matcher, jd0 + shift_s / 86400.0, ra, dec, thr_sets)
            for name, (n_i, p_i, pern_i, per_i) in res.items():
                a = agg[name]
                a["pf_n"] += n_i
                a["pf_pass"] += p_i
                a["pf_per_n"].update(pern_i)
                a["pf_per"].update(per_i)
        row = {"shift_h": shift_h}
        for name, a in agg.items():
            pfx, pfxf = {"literal": ("tk", "pf"), "secure": ("tks", "pfs"), "secure_da99": ("tk99", "pf99")}[name]
            row[f"{pfx}_n"] = a["tk_n"]
            row[f"{pfx}_n_false"] = a["tk_pass"]
            row[f"{pfx}_false_rate"] = (a["tk_pass"] / a["tk_n"]) if a["tk_n"] else np.nan
            row[f"{pfxf}_n"] = a["pf_n"]
            row[f"{pfxf}_n_false"] = a["pf_pass"]
            row[f"{pfxf}_false_rate"] = (a["pf_pass"] / a["pf_n"]) if a["pf_n"] else np.nan
            for c, _, _ in ALT_CLASSES:
                row[f"{pfx}_false_rate_{c}"] = (a["tk_per"][c] / a["tk_per_n"][c]) if a["tk_per_n"][c] else np.nan
                row[f"{pfx}_n_{c}"] = int(a["tk_per_n"][c])
                row[f"{pfxf}_false_rate_{c}"] = (a["pf_per"][c] / a["pf_per_n"][c]) if a["pf_per_n"][c] else np.nan
                row[f"{pfxf}_n_{c}"] = int(a["pf_per_n"][c])
        shift_rows.append(row)
        print(row, flush=True)
    pd.DataFrame(shift_rows).to_csv(out_dir / "false_shifts.csv", index=False)

    matched_tk = have_tk[have_tk["pass"]]
    summary = {
        "n_tuning_nights": len(nights),
        "n_tracklets": int(len(tk)),
        "n_with_object_within_0p5deg": int(len(have_tk)),
        "per_class_perflash_quantiles_deg": per_class_q,
        "per_class_perflash_quantiles_secure_deg": per_class_q_secure,
        "thresholds_secure_deg": {c: {"d_x": v[0], "d_a": v[1]} for c, v in thresholds_secure.items()},
        "n_secure_tracklets": int(len(secure_tk)),
        "thresholds_secure_da99_deg": {c: {"d_x": v[0], "d_a": v[1]} for c, v in thresholds_da99.items()},
        "completeness_secure": completeness,
        "recommended_thresholds_deg": {c: {"d_x": v[0], "d_a": v[1]} for c, v in thresholds.items()},
        "tracklet_recall_at_thresholds": {
            "overall": [int(have_tk["pass"].sum()), int(len(have_tk))],
            "by_class": {c: [int(g["pass"].sum()), int(len(g))] for c, g in have_tk.groupby("alt_class")},
        },
        "alt_class_counts_within0p5": have_tk.alt_class.value_counts().to_dict(),
        "tle_age_days_matched_quantiles": {
            str(q): float(matched_tk.tle_age_days.quantile(q)) for q in (0.5, 0.9, 0.99)
        } if len(matched_tk) else {},
        "false_shifts": shift_rows,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
