"""End-to-end shadow test runner (preregistration.md section 7).

Pipeline: primary nights (non-truncated, IRSA metadata present, pids
present) -> cuts C1-C7 survivors + group labels (cuts.py) -> image
coverage (coverage.py, IRSA joined to alert pids) -> R = O/E with
night-bootstrap CI per group x region x strata variant
(shadow_stat.py). Writes ``results/<tag>_shadow.csv``,
``results/<tag>_cutflow.csv`` and ``results/<tag>_summary.json``; with
``--write-flashes`` also ``results/<tag>_flashes.parquet`` (one row per
unexplained survivor, see :func:`flash_table`; input of ``dossier.select_q3``).

Groups: all survivors, asteroid, star, train, unexplained, excl_ast_star,
satellite (and sat_LEO/MEO/GEO), the current-catalogue asteroid groups
(asteroid_now, asteroid_now_only, unexplained_old, unexplained_now) and
``sample_all`` (every row of the 1% sample.parquet, no cuts). Labels come
from run_satlabel.py and run_astlabel.py files; nights without them are
refused unless ``--allow-unlabelled``.

Regions of the shadow grid: umbra at 42,164 / 8,371 / 16,371 / 26,371 km,
DFS at 42,164 km, and the +-30 deg ecliptic-longitude placebos for both.

Primary result (preregistration Amendment 2): ``unexplained_now`` in g and r
only, umbra at 42,164 km, within-night estimator. Its significance is
calibrated on twelve placebo regions (+-20, 30, 45, 60, 90, 120 deg):
``z = (R - 1) / sqrt(boot_var + sigma_sys^2)`` with ``sigma_sys`` the placebo
scatter in excess of the bootstrap (shadow_stat.calibrated_significance).
Written to ``<tag>_significance.csv`` (p_calibrated is primary, p_bootstrap
secondary), ``<tag>_calibration.csv`` and ``summary.json["primary"]``.

Strata variants: ``base`` = fid x magbin x gal_band x year
(preregistered); ``eclband`` adds ecliptic-latitude band
(|beta| <10, 10-30, >30 deg, from coverage.compute_coverage) and is run
for selected groups on the umbra and DFS.

Blind rule: main-sample nights are refused unless ``--open-main`` is
given (only after the section-11 freeze amendment). Image-level data
(IRSA, pids) are used for all selected nights; candidate tables only
for tuning nights unless ``--open-main``.

Usage (tuning nights, server)::

    nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py \
        --root . --tag tuning_shadow --n-boot 10000

Usage (main sample, after the freeze)::

    nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py \
        --root . --tag main_shadow --open-main --n-boot 10000 \
        --coverage-cache results/coverage_main_shadow.parquet
"""
from __future__ import annotations

import argparse
import json
import multiprocessing
import sys
import time
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

import blind
import coverage as cov
import cuts
import shadow_stat as ss

REGIONS = [
    "umbra_42164",
    "dfs_42164",
    "umbra_8371",
    "umbra_16371",
    "umbra_26371",
    "placebo_p30_umbra_42164",
    "placebo_m30_umbra_42164",
    "placebo_p30_dfs_42164",
    "placebo_m30_dfs_42164",
]
ECL_VARIANT_GROUPS = {"asteroid", "unexplained", "excl_ast_star", "sample_all", "all", "satellite",
                      "unexplained_now", "unexplained_old", "asteroid_now_only", "asteroid_now"}
ECL_VARIANT_REGIONS = {"umbra_42164", "dfs_42164", "placebo_p30_umbra_42164",
                       "placebo_m30_umbra_42164", "placebo_p30_dfs_42164", "placebo_m30_dfs_42164"}
BASE_STRATA = ss.STRATUM_COLS
ECL_STRATA = ss.STRATUM_COLS + ("ecl_band",)
UNION_STRATA = ss.STRATUM_COLS + ("ecl_band",)

# Primary sample and significance (preregistration Amendment 2): unexplained_now
# in g and r only, within-night estimator, DFS/umbra calibrated against the
# twelve rotated placebo regions. i band is secondary.
PRIMARY_GROUP = "unexplained_now"
PRIMARY_BAND = "gr"
PRIMARY_REGION = "umbra_42164"
BANDS = {"gr": (1, 2), "gri": (1, 2, 3)}
CAL_GROUPS = ("unexplained_now", "star", "sat_GEO", "train", "asteroid", "asteroid_now")
CAL_KINDS = ("umbra", "dfs")
CAL_REGIONS = [f"{k}_42164" for k in CAL_KINDS] + [
    f"placebo_{cov.placebo_tag(o)}_{k}_42164" for o in cov.PLACEBO_SHIFTS_DEG for k in CAL_KINDS]
FLASH_REGIONS = list(dict.fromkeys(REGIONS + CAL_REGIONS))


def irsa_path(root: Path, night: str) -> Path:
    suffix = "a" if int(night[6:8]) <= 15 else "b"
    return root / "data" / "irsa_meta" / f"{night[:4]}-{night[4:6]}-{suffix}.parquet"


def select_primary_nights(root: Path, nights_arg, open_main: bool):
    import pyarrow.parquet as pq

    alerts = root / "data" / "alerts"
    if nights_arg:
        nights = sorted(nights_arg)
    else:
        all_nights = sorted(
            p.name for p in alerts.glob("*")
            if p.is_dir() and (p / "done.json").exists()
        )
        # main sample = every night that is not a tuning night (preregistration section 3)
        nights = [n for n in all_nights if blind.is_tuning(n) != bool(open_main)]
    for n in nights:
        if not blind.is_tuning(n) and not open_main:
            raise SystemExit(
                f"{n} is a main-sample night; refusing before the freeze "
                "(pass --open-main only after the preregistration section-11 amendment)"
            )
    primary, skipped = [], {"truncated": [], "no_irsa": [], "no_pids": []}
    irsa_pids: dict[Path, np.ndarray] = {}
    for n in nights:
        d = alerts / n
        done = d / "done.json"
        trunc = False
        if done.exists():
            try:
                trunc = bool(json.loads(done.read_text()).get("truncated", False))
            except Exception:
                trunc = False
        if trunc:
            skipped["truncated"].append(n)
            continue
        irsa = irsa_path(root, n)
        if not irsa.exists():
            skipped["no_irsa"].append(n)
        elif not (d / "pids.parquet").exists():
            skipped["no_pids"].append(n)
        else:
            # A chunk fetched before IRSA published the night exists but holds no row for it.
            if irsa not in irsa_pids:
                irsa_pids[irsa] = np.sort(pq.read_table(irsa, columns=["pid"]).column("pid").to_numpy())
            pids = pq.read_table(d / "pids.parquet", columns=["pid"]).column("pid").to_numpy()
            have = irsa_pids[irsa]
            if len(have) and (have[np.searchsorted(have, pids).clip(max=len(have) - 1)] == pids).any():
                primary.append(n)
            else:
                skipped["no_irsa"].append(n)
    return primary, skipped


def build_coverage(root: Path, primary: list[str], cache: Path | None, rebuild: bool) -> pd.DataFrame:
    import pyarrow.parquet as pq

    if cache is not None and cache.exists() and not rebuild:
        cov_all = pq.read_table(cache).to_pandas(split_blocks=True, self_destruct=True)
        stale = [r for r in FLASH_REGIONS if f"frac_{r}" not in cov_all.columns]
        if stale:
            raise SystemExit(f"coverage cache {cache} lacks {len(stale)} regions (e.g. {stale[0]}); "
                             "rerun with --rebuild-coverage")
        # Filter to the selected nights' pids so a superset cache can be
        # reused for subset runs (attribution checks); warn on big shortfalls.
        files = [root / "data" / "alerts" / n / "pids.parquet" for n in primary]
        pids = np.unique(np.concatenate([pq.read_table(f, columns=["pid"]).column(0).to_numpy()
                                         for f in files if f.exists()]))
        img_pid = cov_all["pid"].to_numpy(dtype=np.int64)
        keep = pids[np.searchsorted(pids, img_pid).clip(max=len(pids) - 1)] == img_pid
        cov_filt = cov_all if keep.all() else cov_all[keep]
        frac = len(cov_filt) / max(1, len(pids))
        print(f"coverage: reusing cache {cache}, filtered {len(cov_all)}->{len(cov_filt)} images "
              f"({frac:.3f} of selected pids)", flush=True)
        if frac < 0.95:
            print("WARNING: cache covers <95% of selected pids; rebuild with --rebuild-coverage", flush=True)
        return cov_filt.reset_index(drop=True)
    alerts = root / "data" / "alerts"
    pid_frames, night_frames = [], []
    for n in primary:
        t = pq.read_table(alerts / n / "pids.parquet", columns=["pid"])
        pid_frames.append(np.asarray(t.column(0).to_pylist(), dtype=np.int64))
        night_frames.append(np.full(t.num_rows, n, dtype=object))
    pids_all = np.concatenate(pid_frames) if pid_frames else np.empty(0, dtype=np.int64)
    nights_all = np.concatenate(night_frames) if night_frames else np.empty(0, dtype=object)
    order = np.argsort(pids_all, kind="stable")
    pids_sorted = pids_all[order]
    nights_sorted = nights_all[order]
    files = sorted({irsa_path(root, n) for n in primary})
    cov_parts = []
    for f in files:
        if not f.exists():
            continue
        frame = pq.read_table(f).to_pandas()
        pos = np.searchsorted(pids_sorted, frame["pid"].to_numpy(dtype=np.int64))
        pos_clip = np.clip(pos, 0, len(pids_sorted) - 1)
        hit = (pos < len(pids_sorted)) & (pids_sorted[pos_clip] == frame["pid"].to_numpy(dtype=np.int64))
        frame = frame.loc[hit].copy()
        frame["night_tarball"] = nights_sorted[pos_clip[hit]]
        if len(frame):
            cov_parts.append(cov.compute_coverage(frame))
            print(f"coverage {f.name}: images={len(frame)}", flush=True)
    if not cov_parts:
        raise RuntimeError("no IRSA/pid images found for selected nights")
    images_cov = pd.concat(cov_parts, ignore_index=True).drop_duplicates("pid")
    if cache is not None:
        cache.parent.mkdir(parents=True, exist_ok=True)
        images_cov.to_parquet(cache, index=False)
        print(f"coverage: wrote cache {cache} rows={len(images_cov)}", flush=True)
    return images_cov


def _jd_mid_lookup(flashes: pd.DataFrame, images_cov: pd.DataFrame) -> pd.Series:
    """Mid-exposure JD of each flash's image (pid -> obsjd_mid)."""
    img = images_cov[["pid", "obsjd_mid"]].drop_duplicates("pid").sort_values("pid")
    pos = np.searchsorted(img["pid"].to_numpy(dtype=np.int64), flashes["pid"].to_numpy(dtype=np.int64))
    pids = img["pid"].to_numpy(dtype=np.int64)
    pos_clip = np.clip(pos, 0, len(pids) - 1)
    hit = (pos < len(pids)) & (pids[pos_clip] == flashes["pid"].to_numpy(dtype=np.int64))
    vals = img["obsjd_mid"].to_numpy(dtype=float)[pos_clip]
    return pd.Series(np.where(hit, vals, np.nan), index=flashes.index)


def prepare_flashes(flashes: pd.DataFrame, images_cov: pd.DataFrame) -> pd.DataFrame:
    """Attach image night/strata (union cols), in_<region> flags, the
    geocentric angle from the anti-solar axis at 42,164 km and the
    geocentric umbra half-angle (``dfs_margin_deg`` = edge - angle: positive
    inside the umbra, >= 2 inside the DFS) once."""
    out = flashes.copy()
    out["jd_mid"] = _jd_mid_lookup(out, images_cov)
    membership = cov.classify_sightlines(
        out["ra"].to_numpy(dtype=float), out["dec"].to_numpy(dtype=float), out["jd_mid"].to_numpy(dtype=float)
    )
    for r in FLASH_REGIONS:
        out[f"in_{r}"] = membership[r]
    out["ang_geocentric_deg"] = membership["ang_geocentric_deg"]
    out["reachable"] = membership["reachable"]
    with np.errstate(invalid="ignore"):
        _unit, sun_dist, _eps = cov._sun_of_date(out["jd_mid"].to_numpy(dtype=float))
        out["umbra_edge_deg"] = cov._umbra_edge_half_angle_deg(cov.PRIMARY_RADIUS_KM, sun_dist)
    out["dfs_margin_deg"] = out["umbra_edge_deg"] - out["ang_geocentric_deg"]
    prepared = ss.attach_flash_strata(out, images_cov, REGIONS[0], stratum_cols=UNION_STRATA)
    return prepared


FLASH_BAND = {1: "g", 2: "r", 3: "i"}
FLASH_ID_COLS = ["candid", "objectId", "night", "night_stat", "pid", "fid", "band", "ra", "dec", "jd",
                 "jd_mid", "magpsf", "group"]
FLASH_GEOM_COLS = ["ang_geocentric_deg", "umbra_edge_deg", "dfs_margin_deg", "reachable"]


def flash_table(prepared: pd.DataFrame) -> pd.DataFrame:
    """Flash-level output (``--write-flashes``): one row per ``unexplained``
    C1-C7 survivor (the Q3 population; the other groups are not written, which
    keeps the main-sample run inside its memory cap).

    ``night`` is the UW tarball night (the key of the blind split and of
    ``data/alerts/<night>``); ``night_stat`` is the image's UTC mid-exposure
    date used as the statistic's night stratum. ``in_<region>`` flags cover
    every shadow region and placebo of the calibration; ``dfs_margin_deg`` is
    the geocentric angle inside the umbra edge (DFS: >= 2). Mover labels are
    not computed here (too slow on dense nights); the dossier stage adds them
    for the flashes it ranks.
    """
    out = prepared.copy()
    out["night_stat"] = out["night"]
    out["night"] = out["night_tarball"] if "night_tarball" in out.columns else out["night"].astype(str)
    out["band"] = out["fid"].map(FLASH_BAND).fillna("?")
    region_cols = [f"in_{r}" for r in FLASH_REGIONS]
    label_cols = [c for c in ("sat_class", "satellite_match", "asteroid_now", "asteroid_alert", "is_train",
                              "ssdistnr", "distpsnr1", "sgscore1", "neargaia", "ecl_band", "gal_band", "maglimit")
                  if c in out.columns]
    cols = [c for c in FLASH_ID_COLS if c in out.columns] + label_cols + FLASH_GEOM_COLS + region_cols
    return out[cols].copy()


def _mag_keys(frame: pd.DataFrame, variant: str) -> list:
    """Per-flash (fid, 0.5-mag bin) keys for template reweighting."""
    fid = frame["fid"].to_numpy()
    magpsf = frame["magpsf"].to_numpy(dtype=float)
    if variant == "magpsf":
        b = np.floor(magpsf * 2.0) / 2.0
    elif variant == "relmaglimit":
        b = np.floor((frame["maglimit"].to_numpy(dtype=float) - magpsf) * 2.0) / 2.0
    else:
        raise ValueError(variant)
    return list(zip(fid.tolist(), b.tolist()))


def _template_weights(target: pd.DataFrame, asteroid: pd.DataFrame, variant: str,
                      asteroid_keys: list | None = None) -> tuple[np.ndarray, list]:
    """Weights w(row-of-asteroid) so the weighted asteroid magnitude
    distribution (per fid x mag bin) matches the target group's.
    Normalised so sum(w) == len(asteroid); keys absent from the target
    get w=0. Fixed full-sample weights; the joint night bootstrap in
    bootstrap_quotient_from_stats resamples both groups together."""
    ka = asteroid_keys if asteroid_keys is not None else _mag_keys(asteroid, variant)
    kt = _mag_keys(target, variant)
    ca = pd.Series(ka).value_counts()
    ct = pd.Series(kt).value_counts()
    share_t = ct / ct.sum()
    share_a = ca / ca.sum()
    wmap = {k: float(share_t[k] / share_a[k]) for k in ca.index if k in share_t.index}
    tot = sum(wmap.get(k, 0.0) * float(ca[k]) for k in ca.index)
    scale = float(ca.sum()) / tot if tot > 0 else 0.0
    w = np.array([wmap.get(k, 0.0) * scale for k in ka], dtype=float)
    return w, ka


def _D_estimate(images_cov, target_prep, asteroid_prep, weights, region, n_boot, seed):
    stats_t = ss.build_sufficient_stats(images_cov, target_prep, region, stratum_cols=ECL_STRATA)
    stats_a = ss.build_sufficient_stats(images_cov, asteroid_prep, region, stratum_cols=ECL_STRATA,
                                        flash_weight=weights)
    return ss.bootstrap_quotient_from_stats(stats_t, stats_a, n_reps=n_boot, seed=seed)


def template_rows(images_cov, groups, n_boot, seed) -> pd.DataFrame:
    """D = R_target / R_asteroid-template for unexplained/sample/star,
    plus R_asteroid by magnitude bin. All under eclband strata."""
    asteroid = groups["asteroid"]
    rows = []
    combo = 0
    for variant in ("magpsf", "relmaglimit"):
        ka = _mag_keys(asteroid, variant)
        for tname in ("unexplained", "sample_all", "star"):
            if tname not in groups or len(groups[tname]) == 0:
                continue
            w, _ = _template_weights(groups[tname], asteroid, variant, asteroid_keys=ka)
            for region in REGIONS:
                res = _D_estimate(images_cov, groups[tname], asteroid, w, region, n_boot, seed + combo)
                combo += 1
                rows.append({"kind": "D", "target": tname, "mag_variant": variant, "region": region,
                             "fid": np.nan, "magbin": np.nan, "n_flashes": int(len(groups[tname])),
                             "D": res["D"], "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"],
                             "p_two_sided": res["p_two_sided"], "R_target": res["R_num"],
                             "R_template": res["R_den"], "O_target": res["O_num"], "E_target": res["E_num"],
                             "O_template_w": res["O_den"], "E_template_w": res["E_den"]})
                print(f"D {tname} {variant} {region}: D={res['D']:.3f} "
                      f"CI=[{res['ci_lo']:.3f},{res['ci_hi']:.3f}] R_t={res['R_num']:.3f} R_tpl={res['R_den']:.3f}", flush=True)
    # R_asteroid by magpsf magnitude bin (umbra + DFS).
    ka = _mag_keys(asteroid, "magpsf")
    asteroid = asteroid.assign(_magkey=ka)
    for (fid, mb), sub in asteroid.groupby("_magkey", sort=True):
        if len(sub) < 200 or not np.isfinite(mb):
            continue
        for region in ("umbra_42164", "dfs_42164"):
            stats = ss.build_sufficient_stats(images_cov, sub, region, stratum_cols=ECL_STRATA)
            res = ss.bootstrap_from_stats(stats, n_reps=max(200, n_boot // 2), seed=seed + combo)
            combo += 1
            rows.append({"kind": "asteroid_R_by_magbin", "target": "asteroid", "mag_variant": "magpsf",
                         "region": region, "fid": fid, "magbin": mb, "n_flashes": int(len(sub)),
                         "D": np.nan, "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"],
                         "p_two_sided": res["p_two_sided"], "R_target": res["R"],
                         "R_template": np.nan, "O_target": res["O"], "E_target": res["E"],
                         "O_template_w": np.nan, "E_template_w": np.nan})
    return pd.DataFrame(rows)


def template_power_rows(images_cov, groups, seed, n_reps: int = 10, n_boot: int = 1000) -> pd.DataFrame:
    """Power of D (unexplained vs magpsf-matched asteroid template):
    (i) plant a deficit by thinning in-region unexplained flashes;
    (ii) inject a zero-in-umbra glint population at fraction g.
    Detection = joint-bootstrap 95% CI for D entirely below 1."""
    rng = np.random.default_rng(seed)
    unexpl = groups["unexplained"]
    asteroid = groups["asteroid"]
    w, _ = _template_weights(unexpl, asteroid, "magpsf")
    rows = []
    for region in ("umbra_42164", "dfs_42164"):
        ast_stats = ss.build_sufficient_stats(images_cov, asteroid, region, stratum_cols=ECL_STRATA, flash_weight=w)
        inreg = unexpl[f"in_{region}"].to_numpy(dtype=bool)
        for f in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5):
            Ds, det = [], 0
            for _ in range(n_reps):
                fw = np.where(inreg & (rng.random(len(unexpl)) < f), 0.0, 1.0)
                stats_t = ss.build_sufficient_stats(images_cov, unexpl, region, stratum_cols=ECL_STRATA, flash_weight=fw)
                res = ss.bootstrap_quotient_from_stats(stats_t, ast_stats, n_reps=n_boot, seed=int(rng.integers(1 << 30)))
                Ds.append(res["D"]); det += bool(np.isfinite(res["ci_hi"]) and res["ci_hi"] < 1.0)
            rows.append({"kind": "deficit", "region": region, "fraction": f, "n_reps": n_reps,
                         "power_ci_below_1": det / n_reps, "mean_D": float(np.nanmean(Ds)), "sd_D": float(np.nanstd(Ds))})
            print(f"power deficit {region} f={f}: power={det / n_reps:.1f} meanD={np.nanmean(Ds):.3f}", flush=True)
    region = "umbra_42164"
    ast_stats = ss.build_sufficient_stats(images_cov, asteroid, region, stratum_cols=ECL_STRATA, flash_weight=w)
    inreg = unexpl[f"in_{region}"].to_numpy(dtype=bool)
    out_idx = np.flatnonzero(~inreg)
    n = len(unexpl)
    for g in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3):
        Ds, det = [], 0
        for _ in range(n_reps):
            n_keep = int(round((1.0 - g) * n))
            idx_keep = rng.choice(n, size=n_keep, replace=False)
            idx_inj = rng.choice(out_idx, size=n - n_keep, replace=True)
            synth = pd.concat([unexpl.iloc[idx_keep], unexpl.iloc[idx_inj]], ignore_index=True)
            stats_t = ss.build_sufficient_stats(images_cov, synth, region, stratum_cols=ECL_STRATA)
            res = ss.bootstrap_quotient_from_stats(stats_t, ast_stats, n_reps=n_boot, seed=int(rng.integers(1 << 30)))
            Ds.append(res["D"]); det += bool(np.isfinite(res["ci_hi"]) and res["ci_hi"] < 1.0)
        rows.append({"kind": "glint_injection", "region": region, "fraction": g, "n_reps": n_reps,
                     "power_ci_below_1": det / n_reps, "mean_D": float(np.nanmean(Ds)), "sd_D": float(np.nanstd(Ds))})
        print(f"power injection g={g}: power={det / n_reps:.1f} meanD={np.nanmean(Ds):.3f}", flush=True)
    return pd.DataFrame(rows)

def per_year_rows(images_cov, groups, n_boot: int = 2000, seed: int = 0) -> pd.DataFrame:
    """Per-year R (eclband strata, pooled estimator) and leave-one-year-out.

    Runs for ``unexplained`` (backward-compatible kind names) and, when the
    current-catalogue labels are present, for ``unexplained_now`` /
    ``unexplained_old`` / ``asteroid_now_only`` with kind
    ``<target>_R_by_year`` / ``<target>_R_loyo``.  Images and flashes are
    both subset by the image's ``year`` stratum value, so each row is a
    self-contained R on that year subset.  The overall within-night
    (``eclnight``) estimates are in the main shadow grid.
    """
    targets = [t for t in ("unexplained", "unexplained_now", "unexplained_old",
                           "asteroid_now_only")
               if groups.get(t) is not None and len(groups[t])]
    if not targets:
        return pd.DataFrame()
    rows = []
    combo = 0
    years = sorted(images_cov["year"].unique().tolist())
    for target in targets:
        frame = groups[target]
        for region in ("umbra_42164", "dfs_42164"):
            for kind in ("by_year", "loyo"):
                for y in years:
                    if kind == "by_year":
                        ic = images_cov[images_cov["year"] == y]
                        fc = frame[frame["year"] == y]
                    else:
                        ic = images_cov[images_cov["year"] != y]
                        fc = frame[frame["year"] != y]
                    stats = ss.build_sufficient_stats(ic, fc, region, stratum_cols=ECL_STRATA)
                    res = ss.bootstrap_from_stats(stats, n_reps=n_boot, seed=seed + combo); combo += 1
                    rows.append({"kind": f"{target}_R_{kind}", "target": target, "mag_variant": "",
                                 "region": region, "fid": np.nan, "magbin": y, "n_flashes": int(len(fc)),
                                 "D": np.nan, "ci_lo": res["ci_lo"], "ci_hi": res["ci_hi"],
                                 "p_two_sided": res["p_two_sided"], "R_target": res["R"], "R_template": np.nan,
                                 "O_target": res["O"], "E_target": res["E"], "O_template_w": np.nan, "E_template_w": np.nan})
    return pd.DataFrame(rows)


def calibration_rows(images_cov, groups, n_boot: int, seed: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Placebo grid and calibrated significance (within-night estimator).

    Returns (regions, significance): one row per group x band x region, and
    one row per group x band x umbra/DFS with sigma_sys, calibrated z/p
    (primary significance) and the plain night-bootstrap p (secondary).
    """
    regions, signif = [], []
    combo = 0
    for band, fids in BANDS.items():
        ic = images_cov[images_cov["fid"].isin(fids)]
        for gname in CAL_GROUPS:
            frame = groups.get(gname)
            if frame is None:
                continue
            frame = frame[frame["fid"].isin(fids)]
            if not len(frame):
                continue
            for kind in CAL_KINDS:
                res = {}
                for offset in (0.0, *cov.PLACEBO_SHIFTS_DEG):
                    region = f"{kind}_42164" if offset == 0 else f"placebo_{cov.placebo_tag(offset)}_{kind}_42164"
                    r = ss.within_night_ratio(ic, frame, region, stratum_cols=ECL_STRATA,
                                              n_reps=n_boot, seed=seed + combo)
                    combo += 1
                    res[offset] = r
                    regions.append({"group": gname, "band": band, "kind": kind, "offset_deg": offset,
                                    "region": region, "n_flashes": int(len(frame)),
                                    **{k: r[k] for k in ("O", "E", "R", "ci_lo", "ci_hi", "boot_var",
                                                         "p_two_sided", "n_nights")}})
                real = res.pop(0.0)
                cal = ss.calibrated_significance(real["R"], real["boot_var"],
                                                 [r["R"] for r in res.values()],
                                                 [r["boot_var"] for r in res.values()])
                signif.append({"group": gname, "band": band, "region": f"{kind}_42164",
                               "O": real["O"], "E": real["E"], "R": real["R"],
                               "ci_lo": real["ci_lo"], "ci_hi": real["ci_hi"],
                               "boot_sd": float(np.sqrt(real["boot_var"])), **cal,
                               "p_bootstrap": real["p_two_sided"]})
                print(f"calibrated {gname} {band} {kind}: R={real['R']:.3f} sigma_sys={cal['sigma_sys']:.3f} "
                      f"z={cal['z_calibrated']:.2f} p={cal['p_calibrated']:.4f} "
                      f"placebo mean={cal['placebo_mean']:.3f} z_c={cal['z_centred']:.2f} p_c={cal['p_centred']:.4f} "
                      f"(bootstrap p={real['p_two_sided']:.4f})", flush=True)
    return pd.DataFrame(regions), pd.DataFrame(signif)


# Main-sample size (~40 M survivors): flashes are prepared in batches and reduced to the
# columns the statistics read, and group subsets are built only while in use.
BATCH_ROWS = 2_000_000
NIGHT_CHUNK = 48
STAT_COLS = ["pid", "night", *UNION_STRATA, "maglimit", "magpsf", *[f"in_{r}" for r in FLASH_REGIONS]]


class Groups(Mapping):
    """name -> flashes, materialised on access from (frame, boolean mask)."""

    def __init__(self, spec: dict[str, tuple[pd.DataFrame, np.ndarray | None]]):
        self.spec = spec

    def __getitem__(self, name):
        frame, mask = self.spec[name]
        return frame if mask is None else frame[mask]

    def __iter__(self):
        return iter(self.spec)

    def __len__(self):
        return len(self.spec)

    def size(self, name) -> int:
        frame, mask = self.spec[name]
        return len(frame) if mask is None else int(mask.sum())


def group_flags(f: pd.DataFrame) -> dict[str, np.ndarray]:
    """Per-flash group membership, as boolean arrays.

    unexplained_old uses the alert-time ssdistnr label only; unexplained_now additionally
    removes asteroid_now objects, i.e. not(asteroid_now or asteroid_alert or star or train
    or satellite). star here is the label_rules star mask (PS1 sgscore or neargaia).
    """
    def arr(x):
        return np.asarray(x, dtype=bool)

    def num(name):
        return pd.to_numeric(f[name], errors="coerce") if name in f.columns else pd.Series(np.nan, index=f.index)

    group = f["group"]
    flags = {name: arr(group == name) for name in ("asteroid", "star", "train", "unexplained", "satellite")}
    flags["excl_ast_star"] = arr(~group.isin(["asteroid", "star"]))
    for cls in ("LEO", "MEO", "GEO"):
        flags[f"sat_{cls}"] = flags["satellite"] & (arr(f["sat_class"] == cls) if "sat_class" in f.columns else False)
    if "asteroid_now" not in f.columns:
        return flags
    ast_now = arr(f["asteroid_now"].fillna(False).astype(bool))
    if "asteroid_alert" in f.columns:
        ast_alert = arr(f["asteroid_alert"].fillna(False).astype(bool))
    else:
        ast_alert = arr((num("ssdistnr") >= 0) & (num("ssdistnr") <= 10))
    star = arr((num("distpsnr1") >= 0) & (num("distpsnr1") <= 1.5) & (num("sgscore1") >= 0.5)) | \
        arr((num("neargaia") >= 0) & (num("neargaia") <= 1.5))
    train = arr(f["is_train"].fillna(False).astype(bool)) if "is_train" in f.columns else flags["train"]
    sat = arr(f["satellite_match"].fillna(False).astype(bool)) if "satellite_match" in f.columns else flags["satellite"]
    flags["asteroid_now"] = ast_now & ~train & ~sat
    flags["asteroid_now_only"] = ast_now & ~ast_alert & ~train & ~sat
    flags["unexplained_old"] = ~ast_alert & ~star & ~train & ~sat
    flags["unexplained_now"] = ~ast_now & ~ast_alert & ~star & ~train & ~sat
    return flags


class Batcher:
    """Collect per-night flash frames; prepare and slim them every BATCH_ROWS rows."""

    def __init__(self, images_cov: pd.DataFrame, flags: bool, write_flashes: bool = False):
        self.images_cov, self.flags, self.write_flashes = images_cov, flags, write_flashes
        self.done_tables = []
        self.pending, self.n_pending, self.n_in = [], 0, 0
        self.done, self.done_flags, self.raw_counts = [], [], pd.Series(dtype=np.int64)

    def add(self, frame: pd.DataFrame):
        self.pending.append(frame)
        self.n_pending += len(frame)
        self.n_in += len(frame)
        if self.n_pending >= BATCH_ROWS:
            self.flush()

    def flush(self):
        if not self.pending:
            return
        raw = pd.concat(self.pending, ignore_index=True)
        self.pending, self.n_pending = [], 0
        if "group" in raw.columns:
            self.raw_counts = self.raw_counts.add(raw["group"].value_counts(), fill_value=0).astype(np.int64)
        prep = prepare_flashes(raw, self.images_cov)
        del raw
        if self.flags:
            self.done_flags.append(group_flags(prep))
        if self.write_flashes:
            unexplained = prep[prep["group"] == "unexplained"]
            self.done_tables.append(flash_table(unexplained))
        self.done.append(prep[[c for c in STAT_COLS if c in prep.columns]].copy())

    def result(self, empty_columns) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
        self.flush()
        if not self.done:
            return prepare_flashes(pd.DataFrame(columns=empty_columns), self.images_cov), {}
        frame = pd.concat(self.done, ignore_index=True)
        self.done = []
        flags = {}
        if self.done_flags:
            names = set().union(*self.done_flags)
            flags = {k: np.concatenate([d.get(k, np.zeros(0, dtype=bool)) for d in self.done_flags]) for k in names}
        return frame, flags


def load_night(n: str) -> dict:
    """One night's labelled C1-C7 survivors and 1% sample (runs in a forked worker)."""
    import pyarrow.parquet as pq

    args, c2 = _NIGHT_CTX
    root = Path(args.root)
    d = root / "data" / "alerts" / n
    res = {"night": n}
    irsa = cuts._irsa_for_night(root, n)
    if (d / "oneoff.parquet").exists():
        df = pq.read_table(d / "oneoff.parquet").to_pandas()
        survivors, res["flow"] = cuts.apply_cuts(df, irsa=irsa, night=n, neighbour_count=c2.night_counts(n, df["candid"]))
        res["sat"] = res["ast"] = (0, 0)
        satlabel_path = (Path(args.satlabel_dir) / f"{n}.parquet") if args.satlabel_dir else None
        if satlabel_path is not None and satlabel_path.exists():
            lab = pq.read_table(satlabel_path).to_pandas()
            smap = dict(zip(lab["candid"], lab["satellite_match"]))
            cmap = dict(zip(lab["candid"], lab["sat_class"])) if "sat_class" in lab.columns else {}
            survivors["satellite_match"] = survivors["candid"].map(smap).fillna(False).astype(bool)
            survivors["sat_class"] = survivors["candid"].map(cmap).fillna("none")
            res["sat"] = (1, int(lab["satellite_match"].sum()) if "satellite_match" in lab.columns else 0)
        astlabel_path = (Path(args.astlabel_dir) / f"{n}.parquet") if args.astlabel_dir else None
        if astlabel_path is not None and astlabel_path.exists():
            alab = pq.read_table(astlabel_path).to_pandas()
            amap = dict(zip(alab["candid"], alab["asteroid_now"]))
            survivors["asteroid_now"] = survivors["candid"].map(amap).fillna(False).astype(bool)
            res["ast"] = (1, int(alab["asteroid_now"].sum()) if "asteroid_now" in alab.columns else 0)
        train_frame = df.assign(_c1=cuts._c1_mask(df)).loc[lambda x: x["_c1"]].drop(columns=["_c1"])
        survivors = cuts.label_groups(survivors, train_frame=train_frame)
        keep = [c for c in ("pid", "candid", "ra", "dec", "jd", "fid", "group", "ssdistnr", "magpsf", "sat_class", "asteroid_now", "asteroid_alert", "is_train", "satellite_match", "distpsnr1", "sgscore1", "neargaia") if c in survivors.columns]
        # night_tarball is the flash table's "night" (the key of the blind split).
        res["survivors"] = survivors[keep].assign(night_tarball=n) if args.write_flashes else survivors[keep]
    if (d / "sample.parquet").exists():
        res["sample"] = pq.read_table(d / "sample.parquet", columns=["pid", "ra", "dec", "fid", "magpsf"]).to_pandas()
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=".", help="repo root containing data/")
    ap.add_argument("--nights", nargs="*", default=None,
                    help="nights to process (default: the tuning nights, or with --open-main the main-sample nights)")
    ap.add_argument("--tag", default="tuning_shadow", help="output tag -> results/<tag>_*.{csv,json}")
    ap.add_argument("--open-main", action="store_true",
                    help="run on the main sample instead of the tuning nights (only after the freeze amendment)")
    ap.add_argument("--n-boot", type=int, default=10_000)
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--coverage-cache", default=None, help="parquet cache for image coverage")
    ap.add_argument("--rebuild-coverage", action="store_true")
    ap.add_argument("--satlabel-dir", default=None,
                    help="dir of per-night satellite label parquet files (run_satlabel.py); "
                         "default <root>/results/satlabels if it exists")
    ap.add_argument("--astlabel-dir", default=None,
                    help="dir of per-night asteroid_now label parquet files (run_astlabel.py); "
                         "default <root>/results/astlabels if it exists")
    ap.add_argument("--template-boot", type=int, default=2000)
    ap.add_argument("--template-power", action="store_true",
                    help="also run the planted-deficit / glint-injection power sims for D")
    ap.add_argument("--only-groups", default=None,
                    help="comma-separated group subset for the shadow grid (attribution runs)")
    ap.add_argument("--only-regions", default=None,
                    help="comma-separated region subset for the shadow grid")
    ap.add_argument("--no-template", action="store_true", help="skip template/per-year section")
    ap.add_argument("--no-calibration", action="store_true", help="skip the placebo calibration")
    ap.add_argument("--allow-unlabelled", action="store_true",
                    help="run even if some nights lack satellite or asteroid label files")
    ap.add_argument("--workers", type=int, default=1, help="processes loading and labelling nights")
    ap.add_argument("--write-flashes", action="store_true",
                    help="also write results/<tag>_flashes.parquet: one row per unexplained survivor with band, "
                         "night, position, in_<region> flags and geocentric angle "
                         "(input of dossier.select_q3)")
    args = ap.parse_args(argv)

    t0 = time.time()
    root = Path(args.root)
    primary, skipped = select_primary_nights(root, args.nights, args.open_main)
    print(f"primary nights: {len(primary)}; skipped truncated={len(skipped['truncated'])} "
          f"no_irsa={len(skipped['no_irsa'])} no_pids={len(skipped['no_pids'])}", flush=True)
    if not primary:
        raise SystemExit("no primary nights selected")

    alerts = root / "data" / "alerts"
    c2 = cuts.C2Table(root)
    c2.require(primary)
    print(f"C2 neighbour counts: data/c2 over {len(c2.nights)} nights", flush=True)
    paths = [alerts / n / "oneoff.parquet" for n in primary if (alerts / n / "oneoff.parquet").exists()]

    if args.satlabel_dir is None and (root / "results" / "satlabels").is_dir():
        args.satlabel_dir = str(root / "results" / "satlabels")
        print(f"satlabels: using default dir {args.satlabel_dir}", flush=True)
    if args.astlabel_dir is None and (root / "results" / "astlabels").is_dir():
        args.astlabel_dir = str(root / "results" / "astlabels")
        print(f"astlabels: using default dir {args.astlabel_dir}", flush=True)
    if not args.allow_unlabelled:
        for kind, ldir in (("satellite", args.satlabel_dir), ("asteroid", args.astlabel_dir)):
            missing = [n for n in primary if (alerts / n / "oneoff.parquet").exists()
                       and not (ldir and (Path(ldir) / f"{n}.parquet").exists())]
            if missing:
                raise SystemExit(f"{len(missing)} nights lack {kind} labels (first {missing[0]}); "
                                 "run the labeller or pass --allow-unlabelled")

    import pyarrow.parquet as pq

    satinfo = {"nights_with_labels": 0, "matched_raw": 0}
    astinfo = {"nights_with_labels": 0, "matched_raw": 0}
    flows = []
    # Workers fork before the image table is loaded: they do not need it, and forking later
    # duplicates its pages (the first main run hit its 40 GB cap that way).
    global _NIGHT_CTX
    _NIGHT_CTX = (args, c2)
    pool = multiprocessing.get_context("fork").Pool(args.workers) if args.workers > 1 else None

    cache = Path(args.coverage_cache) if args.coverage_cache else None
    images_cov = build_coverage(root, primary, cache, args.rebuild_coverage)
    print(f"images: {len(images_cov)} from {images_cov['night'].nunique()} obsjd-nights", flush=True)
    # Columns that neither flash matching nor any statistic reads.
    images_cov = images_cov.drop(columns=["nid", "field", "rcid", "exptime", "seeing",
                                          "gal_lat_deg", "ecl_lat_deg", "night_tarball"], errors="ignore")
    surv = Batcher(images_cov, flags=True, write_flashes=args.write_flashes)
    samp = Batcher(images_cov, flags=False)

    def loaded():
        """Nights in order; at most NIGHT_CHUNK finished nights wait in memory."""
        for lo in range(0, len(primary), NIGHT_CHUNK):
            chunk = primary[lo:lo + NIGHT_CHUNK]
            yield from (pool.imap(load_night, chunk) if pool else map(load_night, chunk))

    # imap keeps night order, so batches (and every output) do not depend on --workers.
    for res in loaded():
        if "flow" in res:
            flows.append(res["flow"])
            satinfo["nights_with_labels"] += res["sat"][0]
            satinfo["matched_raw"] += res["sat"][1]
            astinfo["nights_with_labels"] += res["ast"][0]
            astinfo["matched_raw"] += res["ast"][1]
            surv.add(res["survivors"])
        if "sample" in res:
            samp.add(res["sample"])
        print(f"{res['night']}: done", flush=True)
    if pool:
        pool.close()
        pool.join()

    survivors_prep, flags = surv.result(["pid", "ra", "dec", "fid", "group"])
    sample_prep, _ = samp.result(["pid", "ra", "dec", "fid"])
    images_cov = images_cov.drop(columns="obsjd_mid")
    surv.images_cov = samp.images_cov = None  # release the wider table
    if args.write_flashes:
        (root / "results").mkdir(parents=True, exist_ok=True)
        flash_path = root / "results" / f"{args.tag}_flashes.parquet"
        flashes = pd.concat(surv.done_tables, ignore_index=True)
        flashes.to_parquet(flash_path, index=False)
        print(f"flashes: wrote {flash_path} rows={len(flashes)}", flush=True)
        del flashes
        surv.done_tables = []

    spec = {"all": (survivors_prep, None)}
    for name in ("asteroid", "star", "train", "unexplained", "excl_ast_star"):
        spec[name] = (survivors_prep, flags[name])
    spec["sample_all"] = (sample_prep, None)
    if flags["satellite"].any():
        spec["satellite"] = (survivors_prep, flags["satellite"])
        for cls in ("LEO", "MEO", "GEO"):
            if flags[f"sat_{cls}"].any():
                spec[f"sat_{cls}"] = (survivors_prep, flags[f"sat_{cls}"])
    # Current-catalogue asteroid groups (present when astlabels were merged).
    for name in ("asteroid_now", "asteroid_now_only", "unexplained_old", "unexplained_now"):
        if name in flags:
            spec[name] = (survivors_prep, flags[name])
    groups = Groups(spec)

    rows = []
    combo = 0
    if args.only_groups:
        want_g = set(args.only_groups.split(","))
        groups = Groups({k: v for k, v in groups.spec.items() if k in want_g})
    regions_run = [r for r in REGIONS if not args.only_regions or r in set(args.only_regions.split(","))]
    for gname, gframe in groups.items():
        for region in regions_run:
            variants = [("base", BASE_STRATA)]
            if gname in ECL_VARIANT_GROUPS and region in ECL_VARIANT_REGIONS:
                variants.append(("eclband", ECL_STRATA))
            for vname, scols in variants:
                stats = ss.build_sufficient_stats(images_cov, gframe, region, stratum_cols=scols)
                res = ss.bootstrap_from_stats(stats, n_reps=args.n_boot, seed=args.seed + combo)
                combo += 1
                rows.append({
                    "group": gname, "region": region, "variant": vname,
                    "strata": "x".join(scols),
                    "n_flashes": int(len(gframe)), "n_used": int(res.get("n_flashes_used", len(gframe))),
                    "O": float(res["O"]), "E": float(res["E"]), "R": float(res["R"]),
                    "ci_lo": float(res["ci_lo"]), "ci_hi": float(res["ci_hi"]),
                    "p_two_sided": float(res["p_two_sided"]),
                    "n_nights": int(len(stats["nights"])), "n_strata": int(len(stats["stratum_keys"])),
                })
                print(f"{gname} {region} {vname}: N={len(gframe)} O={res['O']:.0f} "
                      f"E={res['E']:.1f} R={res['R']:.3f} CI=[{res['ci_lo']:.3f},{res['ci_hi']:.3f}]", flush=True)
            # Conditional (within-night) estimator: ecliptic strata + night.
            res = ss.within_night_ratio(images_cov, gframe, region, stratum_cols=ECL_STRATA,
                                        n_reps=args.n_boot, seed=args.seed + combo)
            combo += 1
            rows.append({
                "group": gname, "region": region, "variant": "eclnight",
                "strata": "x".join(ECL_STRATA + ("night",)),
                "n_flashes": int(len(gframe)), "n_used": int(len(gframe)),
                **{k: res[k] for k in ("O", "E", "R", "ci_lo", "ci_hi", "p_two_sided", "n_nights", "n_strata")},
            })
            print(f"{gname} {region} eclnight: N={len(gframe)} O={res['O']:.0f} "
                  f"E={res['E']:.1f} R={res['R']:.3f} CI=[{res['ci_lo']:.3f},{res['ci_hi']:.3f}]", flush=True)
    results = pd.DataFrame(rows)

    results_dir = root / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    results.to_csv(results_dir / f"{args.tag}_shadow.csv", index=False)
    primary_result = None
    if not args.no_calibration:
        cal_regions, signif = calibration_rows(images_cov, groups, args.n_boot, args.seed + 555000)
        cal_regions.to_csv(results_dir / f"{args.tag}_calibration.csv", index=False)
        signif.to_csv(results_dir / f"{args.tag}_significance.csv", index=False)
        if len(signif):
            hit = signif[(signif["group"] == PRIMARY_GROUP) & (signif["band"] == PRIMARY_BAND)
                         & (signif["region"] == PRIMARY_REGION)]
            primary_result = hit.iloc[0].to_dict() if len(hit) else None
    if flows:
        pd.concat(flows, ignore_index=True).to_csv(results_dir / f"{args.tag}_cutflow.csv", index=False)
    template_info = {"present": False}
    if (not args.no_template) and "magpsf" in survivors_prep.columns and len(groups.get("asteroid", [])) and len(groups.get("unexplained", [])):
        tpl = pd.concat([template_rows(images_cov, groups, n_boot=args.template_boot, seed=args.seed + 777000),
                         per_year_rows(images_cov, groups, n_boot=args.template_boot, seed=args.seed + 999000)], ignore_index=True)
        tpl.to_csv(results_dir / f"{args.tag}_template.csv", index=False)
        template_info = {"present": True, "n_boot": args.template_boot,
                         "rows": int(len(tpl)), "power_run": bool(args.template_power)}
        if args.template_power:
            pw = template_power_rows(images_cov, groups, seed=args.seed + 888000)
            pw.to_csv(results_dir / f"{args.tag}_template_power.csv", index=False)

    n_img = len(images_cov)
    group_counts = {k: groups.size(k) for k in groups}
    # Ecliptic-band composition diagnostics (flashes inherit image band via pid).
    area_total = float(images_cov["area_deg2"].sum())
    area_by_band = (images_cov.groupby("ecl_band")["area_deg2"].sum() / area_total).round(4).to_dict()
    flash_ecl: dict[str, dict] = {}
    for gname in ("asteroid", "unexplained", "all", "sample_all"):
        gf = groups.get(gname)
        if gf is not None and len(gf) and "ecl_band" in gf.columns:
            flash_ecl[gname] = (gf["ecl_band"].value_counts(normalize=True).sort_index()).round(4).to_dict()
    summary = {
        "tag": args.tag,
        "primary": primary_result,
        "open_main": bool(args.open_main),
        "n_boot": args.n_boot,
        "seed": args.seed,
        "n_primary_nights": len(primary),
        "primary_nights_first_last": [primary[0], primary[-1]],
        "skipped": {k: v for k, v in skipped.items()},
        "n_images_cov": int(n_img),
        "n_obsjd_nights_in_cov": int(images_cov["night"].nunique()),
        "n_oneoff_rows_input": int(sum(pq.read_metadata(p).num_rows for p in paths)) if paths else 0,
        "n_survivors": int(surv.n_in),
        "n_survivors_dropped_no_image": int(surv.n_in - len(survivors_prep)),
        "n_sample_rows": int(samp.n_in),
        "n_sample_dropped_no_image": int(samp.n_in - len(sample_prep)),
        "survivors_per_image": float(len(survivors_prep) / n_img) if n_img else None,
        "group_counts_used": group_counts,
        "satlabels": {**satinfo, "satlabel_dir": args.satlabel_dir,
                      "satellite_fraction_of_survivors": float(len(groups.get("satellite", [])) / max(1, len(survivors_prep)))},
        "astlabels": {**astinfo, "astlabel_dir": args.astlabel_dir},
        "template": template_info,
        "group_counts_survivors_raw": {k: int(v) for k, v in surv.raw_counts.sort_values(ascending=False).items()},
        "sample_per_image": float(len(sample_prep) / n_img) if n_img else None,
        "image_area_share_by_ecl_band": {str(k): float(v) for k, v in area_by_band.items()},
        "flash_share_by_ecl_band": {g: {str(k): float(v) for k, v in d.items()} for g, d in flash_ecl.items()},
        "regions": REGIONS,
        "strata_base": list(BASE_STRATA),
        "strata_eclband": list(ECL_STRATA),
        "caveats": [
            "C2 isolation counted over selected nights only (incomplete before the freeze).",
            "Satellite and current-catalogue asteroid labels come from run_satlabel.py / run_astlabel.py files.",
            "Night for bootstrap/strata is the IRSA obsjd night inherited via pid, flashes inherit image stratum.",
            "sample_all uses every sample.parquet row with no cuts, as the all-alerts control.",
        ],
        "seconds": round(time.time() - t0, 1),
        "command": ("nice -n 15 ionice -c3 .venv/bin/python src/run_shadow_test.py "
                    f"--root {args.root} --tag {args.tag} --n-boot {args.n_boot}"
                    + (" --open-main" if args.open_main else "")
                    + (f" --coverage-cache {args.coverage_cache}" if args.coverage_cache else "")),
    }
    (results_dir / f"{args.tag}_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))
    return 0




if __name__ == "__main__":
    raise SystemExit(main())
