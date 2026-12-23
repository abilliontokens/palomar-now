"""Q4 glint simulation: how a modern-like satellite-glint population would look on
50-minute POSS-I red plates (preregistration section 10 last bullet, plan Phase 9).

Inputs: ONLY tuning-night measurements (blind rule, `blind.is_tuning`) plus literature
glint durations and plate properties.  No main-sample candidate data is read.

Two sub-commands:

``extract``  (server, reads the alert tables; needs the project checkout)
    Applies the frozen cuts C1-C7 to every primary tuning night exactly as
    ``run_shadow_test.py`` does, labels trains and satellites, and writes small CSV inputs
    (results/q4_glint_sim_inputs_*.csv): the satellite-matched and train flashes with their
    brightness and shape, image denominators, angular rates of the matched satellites
    (SGP4), the glint-train pool before the point-like cut C5, and the POSS-I morphology
    columns of the VASCO-ML files.

``simulate``  (anywhere, reads only the CSV inputs)
    The photometric / geometric model and the prediction tables
    (results/q4_glint_sim_*.csv, results/q4_glint_sim.json).  Docs: docs/q4_glint_sim.md.

Model in one paragraph.  A glint of duration t and peak magnitude m_peak deposits a
fluence F = f_peak t.  A ZTF exposure of length T_z records it as a constant source of
magnitude m_z = m_peak - 2.5 log10(T_z / t) (the alert ``magpsf``).  The same fluence on
a plate of exposure T_p looks like a constant source of magnitude m_p = m_z + 2.5
log10(T_p / T_z) (+5.00 mag for 50 min vs 30 s), so it is detected as a source if m_p
(plus a trail penalty) is brighter than the plate limit.  The object moves omega * t
during the flash, so the image is a point if omega t is below ~1.6 FWHM (moment
elongation <= 1.5, the same criterion as ZTF cut C5) and a trail otherwise; a trail of
length L spreads the same fluence over more sky, which costs 1.25 log10(1 + L / (k FWHM))
mag in a sky-limited matched-filter detection.

Usage::

    # server (scratch copy of this file, checkout supplies the project modules):
    src/jobs.sh run glintsim 6G -- .venv/bin/python /tmp/pn_glintsim/glint_sim.py extract \\
        --root . --out /tmp/pn_glintsim/out
    # anywhere:
    python src/glint_sim.py simulate --inputs results --outdir results
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Constants (every one is an assumption or a measurement named in the docs)
# ---------------------------------------------------------------------------

ZTF_EXPTIME_S = 30.0
ZTF_PIXEL_ARCSEC = 1.01                 # preregistration C5
PLATE_EXPOSURE_S = 50.0 * 60.0          # nominal POSS-I exposure (plate table: 40-70 min)
PLATE_AREA_DEG2 = 43.5                  # measured scan footprint, docs/q4_poss1.md
PLATE_SCALE_ARCSEC_PER_MM = 67.2        # DSS plate header PLTSCALE
PLATE_PIXEL_UM = 25.2845                # DSS plate header XPIXELSZ
PLATE_PIXEL_ARCSEC = PLATE_SCALE_ARCSEC_PER_MM * PLATE_PIXEL_UM * 1e-3  # 1.70 arcsec/px
PLATE_LIMIT_MAG = 20.0                  # 103aE + plexiglass red, assignment
PLATE_FWHM_ARCSEC = 3.0                 # assumed stellar image FWHM on the plate
PLATE_SKY_MAG_ARCSEC2 = 21.0            # assumed dark-sky surface brightness in the plate band
TRAIL_APERTURE_FWHM = 2.0               # point-source matched aperture length in FWHM
ELONG_POINT_MAX = 1.5                   # point-like <=> moment elongation <= 1.5 (as ZTF C5)

# Solar colours (AB), Willmer 2018, ApJS 236, 47: the glint reflects sunlight.
SUN_G_MINUS_R = 0.44
SUN_R_MINUS_I = 0.11
# ZTF r (AB) -> POSS-I E (103aE + plexiglass).  Zero by assumption; swept +-0.5 mag.
PLATE_BAND_OFFSET = 0.0

FID_NAME = {1: "g", 2: "r", 3: "i"}
CLASSES = ("LEO", "MEO", "GEO")

# Glint durations (literature; the only duration inputs).
LEO_DURATION_S = (1e-4, 1e-2)   # Karpov & Peloton 2022: 0.1-10 ms (log-uniform)
GEO_DURATION_S = (0.1, 0.3)     # Nir et al. 2021: 0.1-0.3 s (uniform)


# ---------------------------------------------------------------------------
# Photometric and geometric conversions (unit-tested in test_glint_sim.py)
# ---------------------------------------------------------------------------

def equal_fluence_mag(m, t_from_s, t_to_s):
    """Magnitude of the constant source that, exposed for ``t_to_s``, deposits the fluence
    a constant source of magnitude ``m`` deposits in ``t_from_s``:
    m + 2.5 log10(t_to / t_from).  ZTF 30 s -> 50 min plate: +5.000 mag."""
    return m + 2.5 * np.log10(np.asarray(t_to_s, dtype=float) / np.asarray(t_from_s, dtype=float))


def glint_peak_mag(m_exposure, exposure_s, glint_s):
    """Peak magnitude of a flash of duration ``glint_s`` whose fluence appears, averaged
    over an exposure of ``exposure_s``, as magnitude ``m_exposure``:
    m_peak = m_exposure - 2.5 log10(exposure / glint)."""
    return m_exposure - 2.5 * np.log10(np.asarray(exposure_s, dtype=float) / np.asarray(glint_s, dtype=float))


def to_plate_band(m_ztf, fid, plate_offset: float = PLATE_BAND_OFFSET):
    """ZTF g/r/i magnitude -> plate-band magnitude for a solar-coloured glint
    (r is the reference band: r = g - 0.44 = i + 0.11, then + ``plate_offset``)."""
    m = np.asarray(m_ztf, dtype=float)
    fid = np.asarray(fid)
    shift = np.where(fid == 1, -SUN_G_MINUS_R, np.where(fid == 3, SUN_R_MINUS_I, 0.0))
    return m + shift + plate_offset


def plate_equivalent_mag(m_ztf, fid, exposure_s, plate_exposure_s=PLATE_EXPOSURE_S,
                         plate_offset: float = PLATE_BAND_OFFSET):
    """Constant-source-equivalent plate magnitude of the fluence that ZTF recorded as
    ``m_ztf`` in band ``fid`` during ``exposure_s``."""
    return equal_fluence_mag(to_plate_band(m_ztf, fid, plate_offset), exposure_s,
                             plate_exposure_s)


def trail_length_arcsec(omega_arcsec_s, duration_s):
    """Length of the trail a flash of ``duration_s`` draws on an inertially fixed detector
    (plates are guided on the stars): omega * t."""
    return np.asarray(omega_arcsec_s) * np.asarray(duration_s)


def moment_elongation(length_arcsec, fwhm_arcsec, base_elongation: float = 1.0):
    """Second-moment axis ratio of a Gaussian PSF (FWHM) convolved with a uniform line of
    ``length_arcsec``: variance along = sigma^2 + L^2/12, across = sigma^2.  An intrinsic
    elongation ``base_elongation`` of the un-trailed image is added in quadrature."""
    sigma = np.asarray(fwhm_arcsec) / 2.354820045
    return np.sqrt(base_elongation ** 2 + np.asarray(length_arcsec) ** 2 / (12.0 * sigma ** 2))


def trail_for_elongation(elongation, fwhm_arcsec, base_elongation: float = 1.0):
    """Inverse of :func:`moment_elongation`: the trail length giving ``elongation``."""
    sigma = np.asarray(fwhm_arcsec) / 2.354820045
    arg = np.asarray(elongation) ** 2 - base_elongation ** 2
    return np.sqrt(12.0) * sigma * np.sqrt(np.maximum(arg, 0.0))


def detection_penalty_mag(length_arcsec, fwhm_arcsec, aperture_fwhm: float = TRAIL_APERTURE_FWHM):
    """Magnitudes lost by spreading a fixed fluence over a trail when the detection is
    sky-limited with a matched aperture: S/N = F / sqrt(B A), A grows as
    (k FWHM + L), so the flux needed grows by sqrt(1 + L / (k FWHM))."""
    return 1.25 * np.log10(1.0 + np.asarray(length_arcsec) / (aperture_fwhm * np.asarray(fwhm_arcsec)))


def sky_aperture_mag(sky_mag_arcsec2: float, fwhm_arcsec: float,
                     aperture_fwhm: float = TRAIL_APERTURE_FWHM, length_arcsec: float = 0.0) -> float:
    """Magnitude of the sky inside the matched aperture (width FWHM, length k FWHM + L)."""
    area = fwhm_arcsec * (aperture_fwhm * fwhm_arcsec + length_arcsec)
    return sky_mag_arcsec2 - 2.5 * math.log10(area)


def source_to_sky_ratio(m_source: float, sky_mag_arcsec2: float, fwhm_arcsec: float,
                        aperture_fwhm: float = TRAIL_APERTURE_FWHM, length_arcsec: float = 0.0) -> float:
    """Source fluence / sky fluence inside the matched aperture, both over the same
    exposure.  Far below 1 at the plate limit means the detection is sky/grain limited,
    which is the regime :func:`detection_penalty_mag` assumes."""
    return 10.0 ** (-0.4 * (m_source - sky_aperture_mag(sky_mag_arcsec2, fwhm_arcsec,
                                                          aperture_fwhm, length_arcsec)))


def plate_events_per_flash(plate_area_deg2, plate_exposure_s, total_area_exposure_deg2_s):
    """Expected plate events represented by ONE ZTF flash.  Glint events are Poisson in
    sky area and time, so the rate is 1 / sum_i(A_i T_i) per flash over the ZTF images;
    a plate samples A_plate x T_plate of that."""
    return plate_area_deg2 * plate_exposure_s / total_area_exposure_deg2_s


def fit_exponential_slope(m, lo: float, hi: float) -> float:
    """Maximum-likelihood log-slope beta of dN/dm ~ exp(beta m) on [lo, hi] for the
    magnitudes ``m`` inside that window (truncated exponential).  The count slope per mag
    is alpha = beta / ln 10 (alpha = 0.6 for a Euclidean population)."""
    x = np.asarray(m, dtype=float)
    x = x[(x >= lo) & (x <= hi)]
    if len(x) < 3:
        return float("nan")
    mean = x.mean()
    w = hi - lo

    def mean_trunc(beta: float) -> float:
        if abs(beta) < 1e-8:
            return lo + w / 2.0
        return lo + w * np.exp(beta * w) / np.expm1(beta * w) - 1.0 / beta

    # mean_trunc is monotonic increasing in beta: bisect.
    a, b = -20.0, 20.0
    for _ in range(200):
        c = 0.5 * (a + b)
        if mean_trunc(c) < mean:
            a = c
        else:
            b = c
    return 0.5 * (a + b)


def angular_rate_arcsec_s(unit_a: np.ndarray, unit_b: np.ndarray, dt_s: float) -> float:
    """Great-circle angular rate between two unit vectors ``dt_s`` apart."""
    cross = np.linalg.norm(np.cross(unit_a, unit_b))
    dot = float(np.dot(unit_a, unit_b))
    return math.degrees(math.atan2(cross, dot)) * 3600.0 / dt_s


def altitude_class(alt_km: float) -> str:
    """Same classes as run_satlabel.py: LEO < 2000 km <= MEO < 35000 km <= GEO."""
    if not np.isfinite(alt_km):
        return "none"
    if alt_km < 2000.0:
        return "LEO"
    if alt_km < 35000.0:
        return "MEO"
    return "GEO"


# ---------------------------------------------------------------------------
# extract (server)
# ---------------------------------------------------------------------------

QUANTILES = (0.05, 0.16, 0.25, 0.50, 0.75, 0.84, 0.95)


def _tracklet_summary(c1: pd.DataFrame, raw: pd.Series, survivors_candid: set,
                      sat_candid: set) -> pd.DataFrame:
    """One row per glint train of an exposure (pool before C5): members, angular extent,
    members surviving C1-C7, members matched to a catalogued satellite."""
    lab = raw[raw != ""]
    if lab.empty:
        return pd.DataFrame()
    rows = []
    ra = np.radians(c1["ra"].to_numpy(dtype=float))
    dec = np.radians(c1["dec"].to_numpy(dtype=float))
    unit = np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    pos = {idx: k for k, idx in enumerate(c1.index)}
    for tid, members in lab.groupby(lab):
        ks = np.array([pos[i] for i in members.index])
        u = unit[ks]
        dots = np.clip(u @ u.T, -1.0, 1.0)
        extent = math.degrees(math.acos(dots.min()))
        cand = c1["candid"].to_numpy()[ks]
        rows.append({"tracklet": tid, "n_members": len(ks), "extent_deg": extent,
                     "jd": float(c1["jd"].to_numpy()[ks[0]]),
                     "exptime": float(np.nanmedian(c1["exptime"].to_numpy(dtype=float)[ks])),
                     "n_survive": int(sum(c in survivors_candid for c in cand)),
                     "n_sat_matched": int(sum(c in sat_candid for c in cand))})
    return pd.DataFrame(rows)


def _process_night(root: Path, night: str, neigh, satdir: Path, astdir: Path) -> dict:
    import pyarrow.parquet as pq

    import cuts
    import run_shadow_test as rst
    import tracklets

    df = pq.read_table(root / "data" / "alerts" / night / "oneoff.parquet").to_pandas()
    irsa = cuts._irsa_for_night(root, night)
    exp = pq.read_table(rst.irsa_path(root, night), columns=["pid", "exptime"]).to_pandas()
    exptime = dict(zip(exp["pid"], exp["exptime"]))
    survivors, _flow = cuts.apply_cuts(df, irsa=irsa, night=night, neighbour_count=neigh)
    survivors["exptime"] = survivors["pid"].map(exptime)
    c1 = df[cuts._c1_mask(df)].copy()
    c1["exptime"] = c1["pid"].map(exptime)
    raw = tracklets.label_exposures(c1, cuts="fink_rb")

    lab = pq.read_table(satdir / f"{night}.parquet").to_pandas()
    survivors["satellite_match"] = survivors["candid"].map(
        dict(zip(lab["candid"], lab["satellite_match"]))).fillna(False).astype(bool)
    for col in ("sat_class", "altitude_km", "norad_id"):
        survivors[col] = survivors["candid"].map(dict(zip(lab["candid"], lab[col])))
    survivors["sat_class"] = survivors["sat_class"].fillna("none")
    alab = pq.read_table(astdir / f"{night}.parquet").to_pandas()
    survivors["asteroid_now"] = survivors["candid"].map(
        dict(zip(alab["candid"], alab["asteroid_now"]))).fillna(False).astype(bool)
    survivors = cuts.label_groups(survivors, train_frame=c1)

    seeing = dict(zip(irsa["pid"], irsa["seeing"])) if irsa is not None else {}
    c1["seeing"] = c1["pid"].map(seeing)
    c1["fwhm_ratio"] = c1["fwhm"] / (c1["seeing"] / ZTF_PIXEL_ARCSEC)
    c1["tracklet"] = raw
    pool = c1.loc[raw != "", ["tracklet", "candid", "pid", "fid", "jd", "magpsf", "fwhm",
                              "elong", "seeing", "fwhm_ratio", "exptime", "rb"]].copy()
    pool["night"] = night
    surv_ids = set(survivors["candid"])
    sat_ids = set(survivors.loc[survivors["satellite_match"], "candid"])
    pool["survives"] = pool["candid"].isin(surv_ids)
    tsum = _tracklet_summary(c1, raw, surv_ids, sat_ids)
    if len(tsum):
        tsum["night"] = night

    keep = ["pid", "candid", "jd", "fid", "magpsf", "sigmapsf", "fwhm", "elong", "seeing",
            "fwhm_ratio", "exptime", "maglimit", "group", "is_train", "satellite_match",
            "sat_class", "altitude_km", "norad_id"]
    sel = survivors["is_train"] | survivors["satellite_match"]
    flashes = survivors.loc[sel, keep].copy()
    flashes["night"] = night
    ref_parts = []
    rng = np.random.default_rng(int(night))
    for grp, frac in (("star", 1.0), ("unexplained", 0.02), ("asteroid", 0.005)):
        sub = survivors[survivors["group"] == grp]
        if frac < 1.0 and len(sub):
            sub = sub.sample(frac=frac, random_state=int(rng.integers(1 << 31)))
        ref_parts.append(sub[["group", "fid", "magpsf", "fwhm_ratio", "elong"]])
    ref = pd.concat(ref_parts, ignore_index=True)
    return {"flashes": flashes, "pool": pool, "tracklets": tsum, "ref": ref,
            "n_survivors": len(survivors)}


def _image_denominators(root: Path, primary: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-(night, fid) and per-(year, fid) image counts, summed area and exposure of the
    images that produced a public alert on a primary tuning night (the ZTF denominator)."""
    import pyarrow.parquet as pq

    cols = ["pid", "fid", "exptime", "maglimit", "seeing", "area_deg2", "year"]
    cov = pq.read_table(root / "results" / "coverage_tuning_ast.parquet", columns=cols).to_pandas()
    pids, nights = [], []
    for n in primary:
        p = pq.read_table(root / "data" / "alerts" / n / "pids.parquet", columns=["pid"]).column(0).to_numpy()
        pids.append(p)
        nights.append(np.full(len(p), n, dtype=object))
    pid_all = np.concatenate(pids)
    night_all = np.concatenate(nights)
    order = np.argsort(pid_all, kind="stable")
    pid_all, night_all = pid_all[order], night_all[order]
    pos = np.searchsorted(pid_all, cov["pid"].to_numpy())
    pos = np.clip(pos, 0, len(pid_all) - 1)
    hit = pid_all[pos] == cov["pid"].to_numpy()
    cov = cov.loc[hit].copy()
    cov["night"] = night_all[pos[hit]]
    cov = cov.drop_duplicates("pid")

    def agg(keys):
        g = cov.groupby(keys)
        return g.agg(n_images=("pid", "size"), area_deg2=("area_deg2", "sum"),
                     exptime_s=("exptime", "sum"), mean_exptime_s=("exptime", "mean"),
                     median_maglimit=("maglimit", "median"),
                     median_seeing=("seeing", "median")).reset_index()

    return agg(["night", "fid"]), agg(["year", "fid"])


def _angular_rates(root: Path, flashes: pd.DataFrame, n_per_class: int, seed: int) -> pd.DataFrame:
    """SGP4 topocentric angular rate (relative to the stars, arcsec/s) of the matched
    object at the flash time, for a random sample of matched flashes per altitude class.
    TLE rule as in run_satlabel.py: last TLE at or before the start of the 12 h JD block
    that contains mid-exposure."""
    import satmatch
    from sgp4.api import Satrec, SatrecArray
    from tle_store import TLEStore

    matched = flashes[flashes["satellite_match"] & flashes["sat_class"].isin(CLASSES)].copy()
    rng = np.random.default_rng(seed)
    parts = []
    for cls in CLASSES:
        sub = matched[matched["sat_class"] == cls]
        if len(sub) > n_per_class:
            sub = sub.iloc[rng.choice(len(sub), n_per_class, replace=False)]
        parts.append(sub)
    sel = pd.concat(parts, ignore_index=True)
    sel["jd_mid"] = sel["jd"] + sel["exptime"] / 2.0 / 86400.0
    sel["block"] = np.floor(sel["jd_mid"] * 2.0) / 2.0
    store = TLEStore(root / "data" / "tle_snapshots")
    rows = []
    for block, grp in sel.groupby("block"):
        try:
            snap = store.asof(float(block))
        except FileNotFoundError:
            continue
        store._cache.clear()
        index = {int(n): i for i, n in enumerate(snap["norad_id"])}
        for r in grp.itertuples(index=False):
            i = index.get(int(r.norad_id))
            if i is None:
                continue
            sat = Satrec.twoline2rv(snap["line1"][i], snap["line2"][i])
            times = r.jd_mid + np.array([-2.0, 0.0, 2.0]) / 86400.0
            tr = satmatch.propagate_tracks(SatrecArray([sat]), np.array([int(r.norad_id)]), times)
            u = tr.unit[0]
            if not np.isfinite(u).all():
                continue
            rows.append({"candid": int(r.candid), "night": r.night, "sat_class": r.sat_class,
                         "is_train": bool(r.is_train), "seeing": float(r.seeing),
                         "norad_id": int(r.norad_id), "altitude_km": float(r.altitude_km),
                         "range_km": float(tr.range_km[0, 1]),
                         "omega_arcsec_s": angular_rate_arcsec_s(u[0], u[2], 4.0)})
    return pd.DataFrame(rows)


def _poss1_morphology(root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Quantile table of POSS-I transient shapes: the SUPERVIKTIG psf_ratio / elongation
    columns (few rows are populated) and, as a supplement, the red-FITS morphometry that
    the VASCO-ML feature cache holds for ~all rows (equivalent-circle FWHM in plate pixels
    and ellipticity eps = 1 - b/a, so a/b = 1/(1 - eps)).  Also returns the rows that carry
    the SUPERVIKTIG morphology."""
    base = root / "data" / "poss1" / "VASCO-ML" / "data"
    sv = pd.read_csv(base / "SUPERVIKTIG_HELAVASCO_validated_v4.csv")
    fc = pd.read_parquet(base / "feature_cache.parquet",
                         columns=["psf_ratio", "elongation", "red_fits_fwhm", "red_ellipticity",
                                  "red_fits_snr", "snr"])
    if len(sv) != len(fc):
        raise ValueError("SUPERVIKTIG and feature_cache differ in length")
    fc["a_over_b"] = 1.0 / (1.0 - fc["red_ellipticity"])
    fc["fwhm_arcsec"] = fc["red_fits_fwhm"] * PLATE_PIXEL_ARCSEC
    pops = {
        "SUPERVIKTIG psf_ratio": fc["psf_ratio"],
        "SUPERVIKTIG elongation": fc["elongation"],
        "red-FITS a/b (all)": fc["a_over_b"],
        "red-FITS a/b (red_fits_snr>=15)": fc.loc[fc["red_fits_snr"] >= 15, "a_over_b"],
        "red-FITS FWHM arcsec (all)": fc["fwhm_arcsec"],
        "red-FITS FWHM arcsec (red_fits_snr>=15)": fc.loc[fc["red_fits_snr"] >= 15, "fwhm_arcsec"],
    }
    rows = []
    for name, ser in pops.items():
        x = ser.dropna().to_numpy(dtype=float)
        row = {"population": name, "n": len(x), "mean": float(x.mean())}
        for q in QUANTILES:
            row[f"q{int(round(q * 100)):02d}"] = float(np.quantile(x, q))
        row["frac_le_1.5"] = float((x <= 1.5).mean()) if "psf" not in name and "FWHM" not in name else float("nan")
        row["frac_le_1.0"] = float((x <= 1.0).mean()) if "psf" in name else float("nan")
        rows.append(row)
    subset = fc.loc[fc["elongation"].notna() | fc["psf_ratio"].notna(),
                    ["psf_ratio", "elongation", "snr", "red_fits_fwhm", "red_ellipticity"]]
    return pd.DataFrame(rows), subset.reset_index(drop=True)


def cmd_extract(args: argparse.Namespace) -> int:
    t0 = time.time()
    root = Path(args.root).resolve()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(root / "src"))
    import blind
    import cuts
    import run_shadow_test as rst

    primary, skipped = rst.select_primary_nights(root, None, False)  # tuning nights only
    assert all(blind.is_tuning(n) for n in primary), "blind rule: tuning nights only"
    satdir, astdir = root / "results" / "satlabels", root / "results" / "astlabels"
    alerts = root / "data" / "alerts"
    unlabelled = [n for n in primary if not ((satdir / f"{n}.parquet").exists()
                                              and (astdir / f"{n}.parquet").exists())]
    if unlabelled:
        print(f"nights without satellite/asteroid labels, excluded: {unlabelled}", flush=True)
    primary = [n for n in primary if n not in set(unlabelled)]
    if args.max_nights:
        primary = primary[: args.max_nights]
    print(f"primary tuning nights: {len(primary)}", flush=True)

    paths = [alerts / n / "oneoff.parquet" for n in primary if (alerts / n / "oneoff.parquet").exists()]
    neigh = cuts.neighbour_counts_for_files(paths)

    parts = {"flashes": [], "pool": [], "tracklets": [], "ref": []}
    n_surv = 0
    for k, n in enumerate(primary):
        if not (alerts / n / "oneoff.parquet").exists():
            continue
        res = _process_night(root, n, neigh, satdir, astdir)
        n_surv += res["n_survivors"]
        for key in parts:
            if len(res[key]):
                parts[key].append(res[key])
        if k % 25 == 0:
            print(f"{k + 1}/{len(primary)} {n} flashes={len(res['flashes'])}", flush=True)
    flashes = pd.concat(parts["flashes"], ignore_index=True)
    flashes["year"] = flashes["night"].str[:4].astype(int)
    pool = pd.concat(parts["pool"], ignore_index=True)
    tracks = pd.concat(parts["tracklets"], ignore_index=True)
    ref = pd.concat(parts["ref"], ignore_index=True)
    by_night, by_year = _image_denominators(root, primary)
    print(f"flashes={len(flashes)} pool={len(pool)} trains={len(tracks)} survivors={n_surv}", flush=True)

    flashes.to_parquet(out / "flashes.parquet", index=False)
    omega = _angular_rates(root, flashes, args.n_omega, args.seed)
    morph, subset = _poss1_morphology(root)

    def r3(df: pd.DataFrame) -> pd.DataFrame:
        return df.round(4)

    flashes_csv = flashes.drop(columns=["candid", "pid", "jd", "sigmapsf", "maglimit"]) \
        .assign(norad_id=flashes["norad_id"].fillna(-1).astype(int))
    r3(flashes_csv).to_csv(out / "q4_glint_sim_inputs_flashes.csv", index=False)
    r3(by_night).to_csv(out / "q4_glint_sim_inputs_images_by_night.csv", index=False)
    r3(by_year).to_csv(out / "q4_glint_sim_inputs_images_by_year.csv", index=False)
    r3(omega).to_csv(out / "q4_glint_sim_inputs_omega.csv", index=False)
    r3(tracks.drop(columns=["jd"])).to_csv(out / "q4_glint_sim_inputs_trains.csv", index=False)
    r3(pool[["night", "tracklet", "fid", "magpsf", "fwhm_ratio", "elong", "exptime", "survives"]]
       ).to_csv(out / "q4_glint_sim_inputs_train_pool.csv", index=False)
    r3(ref).to_csv(out / "q4_glint_sim_inputs_shape_ref.csv", index=False)
    r3(morph).to_csv(out / "q4_glint_sim_inputs_poss1_morphology.csv", index=False)
    r3(subset).to_csv(out / "q4_glint_sim_inputs_poss1_superviktig_rows.csv", index=False)
    meta = {"primary_nights": len(primary), "skipped": {k: len(v) for k, v in skipped.items()},
            "n_survivors": int(n_surv), "n_flashes": int(len(flashes)),
            "seconds": round(time.time() - t0, 1)}
    (out / "q4_glint_sim_inputs_meta.json").write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2), flush=True)
    return 0


# ---------------------------------------------------------------------------
# simulate (reads only the CSV inputs)
# ---------------------------------------------------------------------------

VASCO_TRANSIENTS = 107875
VASCO_PLATES = 635
ALERT_RECALL = 0.917        # docs/detection_rate.md: plateau recall of the alert stream
C5_ELONG_MAX = 1.5          # frozen C5 (Amendment 2); the elongation limit is the binding one
C5_FWHM_LO, C5_FWHM_HI = 0.6, 1.6
P_PASS_FLOOR = 0.05         # a flash is never up-weighted by more than 20x for C5 losses
N_LENGTH_DRAWS = 400_000

Duration = tuple  # (lo_s, hi_s, "log" | "uniform")
DEFAULT_DURATIONS: dict[str, Duration] = {
    "LEO": (LEO_DURATION_S[0], LEO_DURATION_S[1], "log"),
    "MEO": (LEO_DURATION_S[0], LEO_DURATION_S[1], "log"),
    "GEO": (GEO_DURATION_S[0], GEO_DURATION_S[1], "uniform"),
    "TRAIN_UNMATCHED": (LEO_DURATION_S[0], LEO_DURATION_S[1], "log"),
}
DEFAULT_OMEGA_POOL = {"LEO": "LEO", "MEO": "MEO", "GEO": "GEO", "TRAIN_UNMATCHED": "GEO"}
GLINT_CLASSES = ("LEO", "MEO", "GEO", "TRAIN_UNMATCHED")
ERAS = {
    "2018-2026 (all tuning nights)": (2018, 2026),
    "2018-2019": (2018, 2019),
    "2020-2022": (2020, 2022),
    "2023-2024": (2023, 2024),
    "2025-2026": (2025, 2026),
}


@dataclass(frozen=True)
class PlateModel:
    """Plate parameters of one prediction (all assumptions in one place)."""

    exposure_s: float = PLATE_EXPOSURE_S
    area_deg2: float = PLATE_AREA_DEG2
    limit_mag: float = PLATE_LIMIT_MAG
    fwhm_arcsec: float = PLATE_FWHM_ARCSEC
    band_offset: float = PLATE_BAND_OFFSET
    aperture_fwhm: float = TRAIL_APERTURE_FWHM
    base_elongation: float = 1.0


@dataclass(frozen=True)
class Scenario:
    """A plate model plus the modelling choices the inputs cannot fix.

    ``completeness`` None means the measured value (non-C5 cuts x alert recall);
    ``c5_correction`` False switches off the correction for trailed glints lost to C5."""

    name: str = "baseline"
    plate: PlateModel = field(default_factory=PlateModel)
    durations: dict = field(default_factory=lambda: dict(DEFAULT_DURATIONS))
    omega_pool: dict = field(default_factory=lambda: dict(DEFAULT_OMEGA_POOL))
    completeness: float | None = None
    c5_correction: bool = True


def glint_classes(fl: pd.DataFrame) -> np.ndarray:
    """Altitude class of each glint flash: the matched object's class (LEO/MEO/GEO) for
    satellite-matched flashes, TRAIN_UNMATCHED for train members without a match."""
    matched = fl["satellite_match"].to_numpy(bool) & fl["sat_class"].isin(CLASSES).to_numpy()
    return np.where(matched, fl["sat_class"].to_numpy(), "TRAIN_UNMATCHED")


def pass_fraction_for_length(omega, lmax, spec: Duration):
    """P(omega * t <= lmax) for a duration t drawn from ``spec`` (analytic)."""
    lo, hi, kind = spec
    with np.errstate(divide="ignore"):
        tmax = np.asarray(lmax, dtype=float) / np.asarray(omega, dtype=float)
    if hi == lo:  # fixed duration: passes iff its trail is short enough
        return (tmax >= lo).astype(float)
    if kind == "log":
        return (np.log10(np.clip(tmax, lo, hi)) - math.log10(lo)) / (math.log10(hi) - math.log10(lo))
    return (np.clip(tmax, lo, hi) - lo) / (hi - lo)


def draw_durations(spec: Duration, n: int, rng: np.random.Generator) -> np.ndarray:
    lo, hi, kind = spec
    u = rng.random(n)
    return 10.0 ** (math.log10(lo) + u * (math.log10(hi) - math.log10(lo))) if kind == "log" \
        else lo + u * (hi - lo)


def length_sample(omega_rows: pd.DataFrame, spec: Duration, e0: float, rng: np.random.Generator,
                  n: int = N_LENGTH_DRAWS, floor: float = P_PASS_FLOOR,
                  c5_correction: bool = True) -> np.ndarray:
    """Sorted sample of trail lengths omega * t of the PARENT glint population of a class.

    omega comes from SGP4 for flashes that survived C5, i.e. biased toward low omega when t
    is broad; each omega is weighted by 1 / P(pass C5 | omega, its image seeing) to undo
    that, then t is drawn from the literature prior."""
    omega = omega_rows["omega_arcsec_s"].to_numpy(float)
    if c5_correction:
        lc5 = trail_for_elongation(C5_ELONG_MAX, omega_rows["seeing"].to_numpy(float), e0)
        w = 1.0 / np.maximum(pass_fraction_for_length(omega, lc5, spec), floor)
    else:
        w = np.ones_like(omega)
    idx = rng.choice(len(omega), size=n, p=w / w.sum())
    return np.sort(omega[idx] * draw_durations(spec, n, rng))


def ecdf(sorted_sample: np.ndarray, x) -> np.ndarray:
    """P(L <= x) from a sorted sample; 0 for x < 0."""
    x = np.asarray(x, dtype=float)
    return np.searchsorted(sorted_sample, x, side="right") / len(sorted_sample) * (x >= 0)


def detection_length_limit(m_plate, limit_mag: float, fwhm_arcsec: float,
                           aperture_fwhm: float = TRAIL_APERTURE_FWHM):
    """Longest trail L at which a fluence of plate-equivalent magnitude ``m_plate`` is still
    detected (penalty(L) <= limit - m_plate); -1 where even a point source is too faint."""
    m = np.asarray(m_plate, dtype=float)
    ratio = 10.0 ** ((limit_mag - m) / 1.25) - 1.0
    return np.where(m <= limit_mag, aperture_fwhm * fwhm_arcsec * ratio, -1.0)


def completeness_from_pool(pool: pd.DataFrame) -> float:
    """Fraction of glint-train members that pass C5 on their own and survive every other
    cut (C1-C4, C6, C7): measured on the tuning-night train pool."""
    c5 = (pool["fwhm_ratio"].between(C5_FWHM_LO, C5_FWHM_HI)) & (pool["elong"] <= C5_ELONG_MAX)
    return float(pool["survives"].sum() / c5.sum())


def flash_frame(fl: pd.DataFrame, scen: Scenario, omega: pd.DataFrame, e0: float,
                rng: np.random.Generator, completeness: float) -> pd.DataFrame:
    """Per-flash probabilities under a scenario.

    p_pass  P(a parent event of this flash's class would have passed C5 in its ZTF image)
    p_det   P(plate detection | flash fluence)    (point or trail, parent L distribution)
    p_pt    P(plate detection AND point-like)
    c       events per ZTF flash after the C5 and other-cut corrections (multiply by
            A_plate T_plate / sum(A T) to get events per plate)."""
    plate = scen.plate
    cls = glint_classes(fl)
    out = pd.DataFrame({"cls": cls, "night": fl["night"].astype(str).to_numpy(),
                        "year": fl["year"].to_numpy()})
    out["m_ztf"] = fl["magpsf"].to_numpy(float)
    out["m_r"] = to_plate_band(out["m_ztf"].to_numpy(), fl["fid"].to_numpy(), 0.0)
    out["m_plate"] = plate_equivalent_mag(fl["magpsf"].to_numpy(float), fl["fid"].to_numpy(),
                                          fl["exptime"].to_numpy(float), plate.exposure_s,
                                          plate.band_offset)
    p_pass = np.ones(len(fl))
    p_det = np.zeros(len(fl))
    p_pt = np.zeros(len(fl))
    l_pt = float(trail_for_elongation(ELONG_POINT_MAX, plate.fwhm_arcsec, plate.base_elongation))
    l_c5 = trail_for_elongation(C5_ELONG_MAX, fl["seeing"].to_numpy(float), e0)
    l_det = detection_length_limit(out["m_plate"].to_numpy(), plate.limit_mag, plate.fwhm_arcsec,
                                   plate.aperture_fwhm)
    for c in GLINT_CLASSES:
        sel = cls == c
        if not sel.any():
            continue
        rows = omega[omega["sat_class"] == scen.omega_pool[c]]
        sample = length_sample(rows, scen.durations[c], e0, rng, c5_correction=scen.c5_correction)
        if scen.c5_correction:
            p_pass[sel] = ecdf(sample, l_c5[sel])
        p_det[sel] = ecdf(sample, l_det[sel])
        p_pt[sel] = ecdf(sample, np.minimum(l_det[sel], l_pt))
    out["p_pass"], out["p_det"], out["p_pt"] = p_pass, p_det, p_pt
    out["c"] = 1.0 / (np.maximum(p_pass, P_PASS_FLOOR) * completeness)
    return out


def night_denominators(images_by_night: pd.DataFrame) -> pd.DataFrame:
    """Per tarball night: sum over ZTF images of area x exposure (deg^2 s), image count,
    area.  Image area and exposure are nearly uncorrelated (30 s for >99% of images), so
    sum(A) x mean(T) per (night, filter) is used."""
    d = images_by_night.copy()
    d["area_time"] = d["area_deg2"] * d["mean_exptime_s"]
    g = d.groupby("night").agg(area_time=("area_time", "sum"), n_images=("n_images", "sum"),
                               area_deg2=("area_deg2", "sum")).reset_index()
    g["night"] = g["night"].astype(str)
    g["year"] = g["night"].str[:4].astype(int)
    return g


def events_per_plate(ff: pd.DataFrame, nights: pd.DataFrame, plate: PlateModel, col: str,
                     year_range: tuple | None = None, cls: str | None = None) -> float:
    """Expected events per plate: A_p T_p sum(c * p_col) / sum(A T) over the selected nights."""
    n = nights if year_range is None else nights[nights["year"].between(*year_range)]
    f = ff if year_range is None else ff[ff["year"].between(*year_range)]
    if cls is not None:
        f = f[f["cls"] == cls]
    num = float((f["c"] * (f[col] if col else 1.0)).sum())
    return plate.area_deg2 * plate.exposure_s * num / float(n["area_time"].sum())


def bootstrap_events(ff: pd.DataFrame, nights: pd.DataFrame, plate: PlateModel, col: str,
                     year_range: tuple | None, n_boot: int, seed: int,
                     cls: str | None = None) -> tuple[float, float]:
    """Night-bootstrap 16-84 percent range of events per plate (nights resampled with
    replacement; flashes and image denominators move together)."""
    n = nights if year_range is None else nights[nights["year"].between(*year_range)]
    f = ff if year_range is None else ff[ff["year"].between(*year_range)]
    if cls is not None:
        f = f[f["cls"] == cls]
    names = n["night"].to_numpy()
    pos = {nm: i for i, nm in enumerate(names)}
    num = np.zeros(len(names))
    vals = f["c"].to_numpy() * (f[col].to_numpy() if col else 1.0)
    np.add.at(num, [pos[x] for x in f["night"].to_numpy()], vals)
    den = n["area_time"].to_numpy()
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(names), size=(n_boot, len(names)))
    est = plate.area_deg2 * plate.exposure_s * num[idx].sum(axis=1) / den[idx].sum(axis=1)
    return float(np.percentile(est, 16)), float(np.percentile(est, 84))


def predicted_detected_lengths(ff: pd.DataFrame, sample: np.ndarray, plate: PlateModel, cls: str,
                               rng: np.random.Generator, n: int = 200_000) -> np.ndarray:
    """Trail lengths of plate-detected events of a class: flash f drawn with weight c_f, L
    from the class sample, kept when L <= the detection limit of that flash's fluence."""
    f = ff[ff["cls"] == cls]
    if f.empty:
        return np.array([])
    l_det = detection_length_limit(f["m_plate"].to_numpy(), plate.limit_mag, plate.fwhm_arcsec,
                                   plate.aperture_fwhm)
    w = f["c"].to_numpy()
    k = rng.choice(len(f), size=n, p=w / w.sum())
    lens = sample[rng.integers(0, len(sample), size=n)]
    return lens[lens <= l_det[k]]


def psf_ratio_of_trail(length_arcsec, fwhm_arcsec):
    """Geometric-mean width of a trailed image over the stellar FWHM, with the along-trail
    width approximated as sqrt(FWHM^2 + L^2): (1 + (L/FWHM)^2)^(1/4)."""
    return (1.0 + (np.asarray(length_arcsec) / np.asarray(fwhm_arcsec)) ** 2) ** 0.25


def wilson_interval(k: int, n: int, z: float = 1.0) -> tuple[float, float]:
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def _read(inputs: Path, name: str) -> pd.DataFrame:
    return pd.read_csv(inputs / f"q4_glint_sim_inputs_{name}.csv")


def load_inputs(inputs: Path) -> dict:
    d = {k: _read(inputs, k) for k in ("flashes", "images_by_night", "images_by_year", "omega",
                                       "trains", "train_pool", "shape_ref", "poss1_morphology")}
    d["flashes"]["night"] = d["flashes"]["night"].astype(str)
    d["omega"]["night"] = d["omega"]["night"].astype(str)
    d["train_pool"]["night"] = d["train_pool"]["night"].astype(str)
    d["trains"]["night"] = d["trains"]["night"].astype(str)
    d["plates"] = pd.read_csv(inputs / "poss1_plates.csv")
    return d


def _q(x, qs=(0.16, 0.5, 0.84)) -> list[float]:
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    return [float(np.quantile(x, q)) if len(x) else float("nan") for q in qs]


def omega_summary(omega: pd.DataFrame, trains: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for cls in CLASSES:
        o = omega[omega["sat_class"] == cls]
        q16, q50, q84 = _q(o["omega_arcsec_s"])
        rows.append({"sample": f"{cls} matched flashes (SGP4)", "n": len(o),
                     "omega_q16": q16, "omega_q50": q50, "omega_q84": q84,
                     "median_altitude_km": float(o["altitude_km"].median()),
                     "median_range_km": float(o["range_km"].median())})
    t = trains.assign(omega_min=trains["extent_deg"] * 3600.0 / trains["exptime"])
    for name, sel in (("trains with a catalogued-object match (extent/exptime, lower bound)",
                       t["n_sat_matched"] > 0),
                      ("trains without a match (extent/exptime, lower bound)", t["n_sat_matched"] == 0)):
        q16, q50, q84 = _q(t.loc[sel, "omega_min"])
        rows.append({"sample": name, "n": int(sel.sum()), "omega_q16": q16, "omega_q50": q50,
                     "omega_q84": q84, "median_altitude_km": float("nan"), "median_range_km": float("nan")})
    return pd.DataFrame(rows)


def trails_table(omega: pd.DataFrame, plate: PlateModel, ztf_seeing: float, e0: float) -> pd.DataFrame:
    """Trail length of a flash of fixed duration, per altitude class at the 16/50/84th percentile
    of the measured angular rate, and what it looks like on the plate and in ZTF."""
    grids = {"LEO": (1e-4, 1e-3, 1e-2), "MEO": (1e-4, 1e-3, 1e-2), "GEO": (0.1, 0.2, 0.3)}
    l_pt = float(trail_for_elongation(ELONG_POINT_MAX, plate.fwhm_arcsec, plate.base_elongation))
    l_c5 = float(trail_for_elongation(C5_ELONG_MAX, ztf_seeing, e0))
    rows = []
    for cls, durs in grids.items():
        w = omega[omega["sat_class"] == cls]["omega_arcsec_s"]
        for t in durs:
            for qn, om in zip(("q16", "q50", "q84"), _q(w)):
                ln = float(trail_length_arcsec(om, t))
                rows.append({
                    "class": cls, "duration_s": t, "omega_quantile": qn, "omega_arcsec_s": om,
                    "trail_arcsec": ln,
                    "trail_over_plate_fwhm": ln / plate.fwhm_arcsec,
                    "plate_elongation": float(moment_elongation(ln, plate.fwhm_arcsec, plate.base_elongation)),
                    "plate_point_like": bool(ln <= l_pt),
                    "plate_penalty_mag": float(detection_penalty_mag(ln, plate.fwhm_arcsec, plate.aperture_fwhm)),
                    "ztf_elongation": float(moment_elongation(ln, ztf_seeing, e0)),
                    "ztf_passes_c5": bool(ln <= l_c5)})
    return pd.DataFrame(rows)


def mag_distribution(ff: pd.DataFrame, n_images: int) -> pd.DataFrame:
    """Plate-equivalent magnitude histogram (0.5 mag bins) of the ZTF glint flashes, per class."""
    edges = np.arange(14.0, 27.01, 0.5)
    rows = []
    for cls in (*GLINT_CLASSES, "ALL"):
        m = ff["m_plate"].to_numpy() if cls == "ALL" else ff.loc[ff["cls"] == cls, "m_plate"].to_numpy()
        h, _ = np.histogram(m, bins=edges)
        cum = np.cumsum(h)
        for lo, n_bin, n_cum in zip(edges[:-1], h, cum):
            rows.append({"class": cls, "m_plate_lo": lo, "m_plate_hi": lo + 0.5, "n_flashes": int(n_bin),
                         "n_cumulative": int(n_cum), "per_image_cumulative": n_cum / n_images})
    return pd.DataFrame(rows)


SLOPE_WINDOW = (20.5, 22.5)   # plate-equivalent magnitudes: brightest range with large counts


def mag_slopes(ff: pd.DataFrame) -> pd.DataFrame:
    """Differential count slope alpha (dN/dm ~ 10^(alpha m)) of the glint flashes in
    ``SLOPE_WINDOW`` by maximum likelihood; alpha = 0.6 is the Euclidean value."""
    rows = []
    for cls in (*GLINT_CLASSES, "ALL"):
        m = ff["m_plate"].to_numpy() if cls == "ALL" else ff.loc[ff["cls"] == cls, "m_plate"].to_numpy()
        inside = (m >= SLOPE_WINDOW[0]) & (m <= SLOPE_WINDOW[1])
        rows.append({"class": cls, "window_lo": SLOPE_WINDOW[0], "window_hi": SLOPE_WINDOW[1],
                     "n_in_window": int(inside.sum()),
                     "alpha_per_mag": fit_exponential_slope(m, *SLOPE_WINDOW) / math.log(10.0)})
    return pd.DataFrame(rows)


def _shape_row(name: str, ratio, elong) -> dict:
    ratio = np.asarray(ratio, dtype=float)
    elong = np.asarray(elong, dtype=float)
    r16, r50, r84 = _q(ratio)
    e16, e50, e84 = _q(elong)
    ok = np.isfinite(elong)
    return {"population": name, "n": int(ok.sum()),
            "fwhm_ratio_q16": r16, "fwhm_ratio_q50": r50, "fwhm_ratio_q84": r84,
            "elong_q16": e16, "elong_q50": e50, "elong_q84": e84,
            "frac_elong_le_1.5": float((elong[ok] <= 1.5).mean()) if ok.any() else float("nan")}


def ztf_shapes(fl: pd.DataFrame, pool: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    rows = []
    sat = fl["satellite_match"].to_numpy(bool)
    for cls in CLASSES:
        s = fl[sat & (fl["sat_class"] == cls).to_numpy()]
        rows.append(_shape_row(f"ZTF satellite-matched {cls} (after C1-C7)", s["fwhm_ratio"], s["elong"]))
    tr = fl[fl["is_train"].to_numpy(bool)]
    rows.append(_shape_row("ZTF train members (after C1-C7)", tr["fwhm_ratio"], tr["elong"]))
    rows.append(_shape_row("ZTF train pool before C3-C7 (Fink tracklet members)", pool["fwhm_ratio"], pool["elong"]))
    for g, label in (("star", "ZTF star-labelled flashes (point-source reference)"),
                     ("unexplained", "ZTF unexplained flashes (2% sample)"),
                     ("asteroid", "ZTF asteroid flashes (0.5% sample)")):
        s = ref[ref["group"] == g]
        rows.append(_shape_row(label, s["fwhm_ratio"], s["elong"]))
    return pd.DataFrame(rows)


def c5_check(pool: pd.DataFrame, ref: pd.DataFrame, images_by_night: pd.DataFrame, scen: Scenario,
             omega: pd.DataFrame, e0: float, rng: np.random.Generator) -> pd.DataFrame:
    """Does the duration x omega prior reproduce how many glint-train members C5 removes?

    Observed: fraction of train-pool members passing the C5 window (0.6-1.6 x seeing in
    FWHM and elong <= 1.5, which in this data is not binding: ``elong`` is already capped
    near 1.6 in the alert tables, and 99.9% of pool members have elong <= 1.5), against the
    same fraction for star-labelled flashes.  Predicted: P(L <= L_C5) at each member's own
    seeing, where the circularised-FWHM part of the window gives L_C5 = 1.645 FWHM."""
    seeing = images_by_night.assign(night=images_by_night["night"].astype(str)) \
        .groupby(["night", "fid"])["median_seeing"].first()
    see = pool.join(seeing, on=["night", "fid"])["median_seeing"].to_numpy(float)
    stars = ref[ref["group"] == "star"]
    rows = []
    ok = np.isfinite(pool["fwhm_ratio"].to_numpy())
    c5 = (pool["fwhm_ratio"].between(C5_FWHM_LO, C5_FWHM_HI) & (pool["elong"] <= C5_ELONG_MAX)).to_numpy()
    for name, sel in (("train pool, C5 window", c5),
                      ("train pool, fwhm_ratio <= 1.6", pool["fwhm_ratio"].to_numpy() <= C5_FWHM_HI),
                      ("train pool, elong <= 1.5", pool["elong"].to_numpy() <= C5_ELONG_MAX)):
        k, n = int(sel[ok].sum()), int(ok.sum())
        lo, hi = wilson_interval(k, n)
        rows.append({"quantity": f"observed fraction: {name}", "value": k / n, "lo": lo, "hi": hi, "n": n})
    ok_s = np.isfinite(stars["fwhm_ratio"].to_numpy())
    sel_s = (stars["fwhm_ratio"].between(C5_FWHM_LO, C5_FWHM_HI) & (stars["elong"] <= C5_ELONG_MAX)).to_numpy()
    k, n = int(sel_s[ok_s].sum()), int(ok_s.sum())
    lo, hi = wilson_interval(k, n)
    rows.append({"quantity": "observed fraction: star flashes, C5 window (noise floor)",
                 "value": k / n, "lo": lo, "hi": hi, "n": n})
    rows.append({"quantity": "observed fraction: train members that survive C1-C7",
                 "value": float(pool["survives"].mean()), "lo": float("nan"), "hi": float("nan"),
                 "n": len(pool)})
    l_c5 = trail_for_elongation(C5_ELONG_MAX, see, e0)
    for label, pool_cls in (("LEO omega, K&P 0.1-10 ms", "LEO"), ("MEO omega, K&P 0.1-10 ms", "MEO"),
                            ("GEO omega, Nir 0.1-0.3 s", "GEO")):
        spec = scen.durations[pool_cls]
        sample = length_sample(omega[omega["sat_class"] == pool_cls], spec, e0, rng,
                               c5_correction=False)
        p = ecdf(sample, l_c5[np.isfinite(l_c5)])
        rows.append({"quantity": f"model P(trail passes C5): {label}",
                     "value": float(p.mean()), "lo": float("nan"), "hi": float("nan"), "n": int(len(p))})
    return pd.DataFrame(rows)


def plate_shapes(ff: pd.DataFrame, scen: Scenario, omega: pd.DataFrame, e0: float,
                 rng: np.random.Generator, poss_morph: pd.DataFrame) -> pd.DataFrame:
    """Predicted appearance of glints on the plate next to the POSS-I transient columns.

    'parent' rows: all glint events regardless of brightness (prior trail-length distribution);
    'detected' rows: only those above the plate limit (needs bright flashes in the sample)."""
    plate = scen.plate
    rows = []
    for cls in GLINT_CLASSES:
        rows_o = omega[omega["sat_class"] == scen.omega_pool[cls]]
        sample = length_sample(rows_o, scen.durations[cls], e0, rng, c5_correction=scen.c5_correction)
        det = predicted_detected_lengths(ff, sample, plate, cls, rng)
        for label, lens in ((f"model {cls}: all glint events (parent)", sample),
                            (f"model {cls}: plate-detected events", det)):
            if len(lens) == 0:
                continue
            el = moment_elongation(lens, plate.fwhm_arcsec, plate.base_elongation)
            pr = psf_ratio_of_trail(lens, plate.fwhm_arcsec)
            r16, r50, r84 = _q(pr)
            e16, e50, e84 = _q(el)
            rows.append({"population": label, "n": int(len(lens)),
                         "fwhm_ratio_q16": r16, "fwhm_ratio_q50": r50, "fwhm_ratio_q84": r84,
                         "elong_q16": e16, "elong_q50": e50, "elong_q84": e84,
                         "frac_elong_le_1.5": float((el <= ELONG_POINT_MAX).mean())})
    for _, r in poss_morph.iterrows():
        rows.append({"population": f"POSS-I observed: {r['population']}", "n": int(r["n"]),
                     "fwhm_ratio_q16": r["q16"] if "psf" in r["population"] else float("nan"),
                     "fwhm_ratio_q50": r["q50"] if "psf" in r["population"] else float("nan"),
                     "fwhm_ratio_q84": r["q84"] if "psf" in r["population"] else float("nan"),
                     "elong_q16": r["q16"] if "a/b" in r["population"] or "elongation" in r["population"] else float("nan"),
                     "elong_q50": r["q50"] if "a/b" in r["population"] or "elongation" in r["population"] else float("nan"),
                     "elong_q84": r["q84"] if "a/b" in r["population"] or "elongation" in r["population"] else float("nan"),
                     "frac_elong_le_1.5": r["frac_le_1.5"]})
    return pd.DataFrame(rows)


def peak_mag_table(ff: pd.DataFrame, exposure_s: float = ZTF_EXPTIME_S) -> pd.DataFrame:
    """Peak magnitude (r-equivalent) of the flashes of each class if every flash had the
    stated duration, from m_peak = m_ZTF - 2.5 log10(T_exp / t); the ZTF magnitude itself
    is the t = T_exp row."""
    grids = {"LEO": (1e-4, 1e-3, 1e-2), "MEO": (1e-4, 1e-3, 1e-2), "GEO": (0.1, 0.2, 0.3),
             "TRAIN_UNMATCHED": (1e-4, 1e-3, 1e-2)}
    rows = []
    for cls, durs in grids.items():
        m = ff.loc[ff["cls"] == cls, "m_r"].to_numpy()
        for t in (exposure_s, *durs):
            q16, q50, q84 = _q(glint_peak_mag(m, exposure_s, t))
            rows.append({"class": cls, "duration_s": t, "n": len(m), "m_q16": q16, "m_q50": q50,
                         "m_q84": q84, "m_brightest": float(glint_peak_mag(m.min(), exposure_s, t))
                         if len(m) else float("nan")})
    return pd.DataFrame(rows)


def sensitivity_scenarios() -> list[Scenario]:
    base = Scenario()
    p = base.plate
    leo_short = {**DEFAULT_DURATIONS, "LEO": (1e-4, 1e-4, "log"), "MEO": (1e-4, 1e-4, "log"),
                 "TRAIN_UNMATCHED": (1e-4, 1e-4, "log")}
    leo_long = {**DEFAULT_DURATIONS, "LEO": (1e-2, 1e-2, "log"), "MEO": (1e-2, 1e-2, "log"),
                "TRAIN_UNMATCHED": (1e-2, 1e-2, "log")}
    return [
        base,
        Scenario("plate limit 19.0", replace(p, limit_mag=19.0)),
        Scenario("plate limit 21.0", replace(p, limit_mag=21.0)),
        Scenario("plate FWHM 2.0 arcsec", replace(p, fwhm_arcsec=2.0)),
        Scenario("plate FWHM 4.0 arcsec", replace(p, fwhm_arcsec=4.0)),
        Scenario("plate FWHM 5.8 arcsec (VASCO red-FITS median)", replace(p, fwhm_arcsec=5.8)),
        Scenario("plate band offset -0.5 mag", replace(p, band_offset=-0.5)),
        Scenario("plate band offset +0.5 mag", replace(p, band_offset=0.5)),
        Scenario("plate exposure 40 min", replace(p, exposure_s=40 * 60.0)),
        Scenario("plate exposure 70 min", replace(p, exposure_s=70 * 60.0)),
        Scenario("trail aperture k=1 FWHM", replace(p, aperture_fwhm=1.0)),
        Scenario("trail aperture k=3 FWHM", replace(p, aperture_fwhm=3.0)),
        Scenario("plate base elongation 1.2", replace(p, base_elongation=1.2)),
        Scenario("durations: LEO/MEO/unmatched fixed 0.1 ms", durations=leo_short),
        Scenario("durations: LEO/MEO/unmatched fixed 10 ms", durations=leo_long),
        Scenario("durations: GEO fixed 0.1 s", durations={**DEFAULT_DURATIONS, "GEO": (0.1, 0.1, "uniform")}),
        Scenario("durations: GEO fixed 0.3 s", durations={**DEFAULT_DURATIONS, "GEO": (0.3, 0.3, "uniform")}),
        Scenario("durations: MEO as GEO (0.1-0.3 s)", durations={**DEFAULT_DURATIONS, "MEO": DEFAULT_DURATIONS["GEO"]}),
        Scenario("unmatched trains use MEO angular rates",
                 omega_pool={**DEFAULT_OMEGA_POOL, "TRAIN_UNMATCHED": "MEO"}),
        Scenario("no correction for glints lost to C5", c5_correction=False),
        Scenario("no completeness correction (cuts, recall)", completeness=1.0),
        Scenario("durations: LEO/MEO/unmatched capped at 1 ms",
                 durations={**DEFAULT_DURATIONS, "LEO": (1e-4, 1e-3, "log"), "MEO": (1e-4, 1e-3, "log"),
                            "TRAIN_UNMATCHED": (1e-4, 1e-3, "log")}),
        Scenario("unmatched trains use LEO angular rates",
                 omega_pool={**DEFAULT_OMEGA_POOL, "TRAIN_UNMATCHED": "LEO"}),
        Scenario("completeness 0.05 (brightness-dependent stress test)", completeness=0.05),
    ]


def _totals(fl, nights, omega, e0, completeness, scen: Scenario, seed: int) -> dict:
    ff = flash_frame(fl, scen, omega, e0, np.random.default_rng(seed),
                     scen.completeness if scen.completeness is not None else completeness)
    plate = scen.plate
    det = events_per_plate(ff, nights, plate, "p_det")
    pt = events_per_plate(ff, nights, plate, "p_pt")
    return {"scenario": scen.name, "N_detected": det, "N_point": pt, "N_trailed": det - pt,
            "point_fraction": pt / det if det > 0 else float("nan"),
            "n_flashes_above_limit": int((ff["m_plate"] <= plate.limit_mag).sum()),
            "events_zdepth": events_per_plate(ff, nights, plate, None),
            "vasco_over_predicted": VASCO_TRANSIENTS / VASCO_PLATES / det if det > 0 else float("inf")}


def prediction_rows(ff, nights, plate: PlateModel, n_boot: int, seed: int) -> list[dict]:
    vasco = VASCO_TRANSIENTS / VASCO_PLATES
    rows = []
    for era, yr in ERAS.items():
        n_e = nights[nights["year"].between(*yr)]
        f_e = ff[ff["year"].between(*yr)]
        for cls in (*GLINT_CLASSES, "ALL"):
            c = None if cls == "ALL" else cls
            f = f_e if c is None else f_e[f_e["cls"] == c]
            det = events_per_plate(ff, nights, plate, "p_det", yr, c)
            pt = events_per_plate(ff, nights, plate, "p_pt", yr, c)
            lo, hi = bootstrap_events(ff, nights, plate, "p_det", yr, n_boot, seed, c)
            rows.append({
                "population": "modern-like (ZTF tuning nights)", "era": era, "class": cls,
                "n_ztf_flashes": int(len(f)), "n_ztf_images": int(n_e["n_images"].sum()),
                "flashes_per_image": len(f) / float(n_e["n_images"].sum()),
                "events_per_plate_at_ztf_depth": events_per_plate(ff, nights, plate, None, yr, c),
                "n_flashes_above_plate_limit": int((f["m_plate"] <= plate.limit_mag).sum()),
                "N_detected_per_plate": det, "N_detected_p16": lo, "N_detected_p84": hi,
                "N_point_per_plate": pt, "N_trailed_per_plate": det - pt,
                "vasco_per_plate": vasco,
                "vasco_over_predicted": vasco / det if det > 0 else float("inf")})
    rows.append({"population": "1950s (no artificial satellites existed; first launch 1957-10-04)",
                 "era": "POSS-I 1949-1956", "class": "ALL", "n_ztf_flashes": 0, "n_ztf_images": 0,
                 "flashes_per_image": 0.0, "events_per_plate_at_ztf_depth": 0.0,
                 "n_flashes_above_plate_limit": 0, "N_detected_per_plate": 0.0, "N_detected_p16": 0.0,
                 "N_detected_p84": 0.0, "N_point_per_plate": 0.0, "N_trailed_per_plate": 0.0,
                 "vasco_per_plate": vasco, "vasco_over_predicted": float("inf")})
    return rows


def plate_totals(fl, nights, omega, e0, completeness, plates: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Baseline prediction for every catalogue plate with its own exposure and footprint."""
    rows = []
    for minutes, grp in plates.groupby(plates["exposure_min"].round()):
        plate = PlateModel(exposure_s=float(minutes) * 60.0, area_deg2=float(grp["area_deg2"].mean()))
        ff = flash_frame(fl, Scenario(plate=plate), omega, e0, np.random.default_rng(seed), completeness)
        det = events_per_plate(ff, nights, plate, "p_det")
        pt = events_per_plate(ff, nights, plate, "p_pt")
        rows.append({"exposure_min": float(minutes), "n_plates": len(grp),
                     "N_detected_per_plate": det, "N_point_per_plate": pt,
                     "n_vasco_transients": int(grp["n_transients"].sum())})
    out = pd.DataFrame(rows)
    out["N_detected_total"] = out["N_detected_per_plate"] * out["n_plates"]
    return out


def cmd_simulate(args: argparse.Namespace) -> int:
    t0 = time.time()
    inputs, outdir = Path(args.inputs), Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    d = load_inputs(inputs)
    fl, pool, ref, omega = d["flashes"], d["train_pool"], d["shape_ref"], d["omega"]
    nights = night_denominators(d["images_by_night"])
    e0 = float(ref.loc[ref["group"] == "star", "elong"].median())
    comp_cuts = completeness_from_pool(pool)
    completeness = comp_cuts * ALERT_RECALL
    base = Scenario()
    ztf_seeing = float(fl["seeing"].median())

    ff = flash_frame(fl, base, omega, e0, np.random.default_rng(args.seed), completeness)
    pred = pd.DataFrame(prediction_rows(ff, nights, base.plate, args.n_boot, args.seed))
    pred.to_csv(outdir / "q4_glint_sim_predictions.csv", index=False, float_format="%.6g")

    sens = pd.DataFrame([_totals(fl, nights, omega, e0, completeness, s, args.seed)
                         for s in sensitivity_scenarios()])
    sens.to_csv(outdir / "q4_glint_sim_sensitivity.csv", index=False, float_format="%.6g")

    plates = plate_totals(fl, nights, omega, e0, completeness, d["plates"], args.seed)
    plates.to_csv(outdir / "q4_glint_sim_plates.csv", index=False, float_format="%.6g")

    mag_distribution(ff, int(nights["n_images"].sum())).to_csv(
        outdir / "q4_glint_sim_mag_distribution.csv", index=False, float_format="%.6g")
    peak_mag_table(ff).to_csv(outdir / "q4_glint_sim_peak_mags.csv", index=False, float_format="%.6g")
    mag_slopes(ff).to_csv(outdir / "q4_glint_sim_mag_slopes.csv", index=False, float_format="%.6g")
    omega_summary(omega, d["trains"]).to_csv(outdir / "q4_glint_sim_omega_summary.csv",
                                             index=False, float_format="%.6g")
    trails_table(omega, base.plate, ztf_seeing, e0).to_csv(
        outdir / "q4_glint_sim_trails.csv", index=False, float_format="%.6g")
    shapes = pd.concat([ztf_shapes(fl, pool, ref),
                        plate_shapes(ff, base, omega, e0, np.random.default_rng(args.seed + 1),
                                     d["poss1_morphology"])], ignore_index=True)
    shapes.to_csv(outdir / "q4_glint_sim_shapes.csv", index=False, float_format="%.6g")
    c5 = c5_check(pool, ref, d["images_by_night"], base, omega, e0, np.random.default_rng(args.seed + 2))
    c5.to_csv(outdir / "q4_glint_sim_c5_check.csv", index=False, float_format="%.6g")

    allrow = pred[(pred["era"] == list(ERAS)[0]) & (pred["class"] == "ALL")].iloc[0]
    summary = {
        "assumptions": {
            "plate_exposure_s": PLATE_EXPOSURE_S, "plate_area_deg2": PLATE_AREA_DEG2,
            "plate_limit_mag": PLATE_LIMIT_MAG, "plate_fwhm_arcsec": PLATE_FWHM_ARCSEC,
            "plate_pixel_arcsec": PLATE_PIXEL_ARCSEC, "plate_band_offset": PLATE_BAND_OFFSET,
            "sky_mag_arcsec2": PLATE_SKY_MAG_ARCSEC2, "trail_aperture_fwhm": TRAIL_APERTURE_FWHM,
            "durations_s": {k: list(v) for k, v in DEFAULT_DURATIONS.items()},
            "omega_pool": DEFAULT_OMEGA_POOL,
            "alert_recall": ALERT_RECALL, "completeness_cuts": comp_cuts,
            "completeness_total": completeness, "star_elongation_e0": e0,
            "ztf_median_seeing_arcsec": ztf_seeing},
        "inputs": {"n_flashes": int(len(fl)), "n_images": int(nights["n_images"].sum()),
                   "n_nights": int(len(nights)),
                   "ztf_area_time_deg2_s": float(nights["area_time"].sum())},
        "baseline": {k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else v)
                     for k, v in allrow.to_dict().items()},
        "plates_total_detected": float(plates["N_detected_total"].sum()),
        "vasco_total": VASCO_TRANSIENTS, "seconds": round(time.time() - t0, 1),
    }
    (outdir / "q4_glint_sim.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    ex = sub.add_parser("extract", help="server: read tuning-night alert tables, write CSV inputs")
    ex.add_argument("--root", default=".", help="project checkout containing data/ and src/")
    ex.add_argument("--out", required=True, help="output directory for q4_glint_sim_inputs_*.csv")
    ex.add_argument("--max-nights", type=int, default=0, help="debug: first N primary nights only")
    ex.add_argument("--n-omega", type=int, default=400, help="matched flashes per class for SGP4 rates")
    ex.add_argument("--seed", type=int, default=20261223)
    ex.set_defaults(func=cmd_extract)
    si = sub.add_parser("simulate", help="model and tables from the CSV inputs")
    si.add_argument("--inputs", default="results", help="dir with q4_glint_sim_inputs_*.csv and poss1_plates.csv")
    si.add_argument("--outdir", default="results")
    si.add_argument("--n-boot", type=int, default=2000)
    si.add_argument("--seed", type=int, default=20261223)
    si.set_defaults(func=cmd_simulate)
    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
