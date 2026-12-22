"""End-to-end shadow test runner (preregistration.md section 7).

Pipeline: primary nights (non-truncated, IRSA metadata present, pids
present) -> cuts C1-C7 survivors + group labels (cuts.py) -> image
coverage (coverage.py, IRSA joined to alert pids) -> R = O/E with
night-bootstrap CI per group x region x strata variant
(shadow_stat.py). Writes ``results/<tag>_shadow.csv``,
``results/<tag>_cutflow.csv`` and ``results/<tag>_summary.json``.

Groups: all survivors, asteroid, star, train, unexplained,
excl_ast_star (survivors minus asteroid/star) and ``sample_all`` (every
row of the 1% sample.parquet, no cuts). The satellite group is not
labelled here (no ``satellite_match`` column is produced yet); such
flashes currently land in unexplained/asteroid.

Regions: umbra at 42,164 / 8,371 / 16,371 / 26,371 km, DFS at
42,164 km, and the +-30 deg ecliptic-longitude placebos for both the
umbra and the DFS at 42,164 km.

Strata variants: ``base`` = fid x magbin x gal_band x year
(preregistered); ``eclband`` adds ecliptic-latitude band
(|beta| <10, 10-30, >30 deg, from coverage.compute_coverage) and is run
for asteroid / unexplained / excl_ast_star on the umbra and DFS.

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
import sys
import time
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


def irsa_path(root: Path, night: str) -> Path:
    suffix = "a" if int(night[6:8]) <= 15 else "b"
    return root / "data" / "irsa_meta" / f"{night[:4]}-{night[4:6]}-{suffix}.parquet"


def select_primary_nights(root: Path, nights_arg, open_main: bool):
    alerts = root / "data" / "alerts"
    if nights_arg:
        nights = sorted(nights_arg)
    else:
        all_nights = sorted(
            p.name for p in alerts.glob("*")
            if p.is_dir() and (p / "done.json").exists()
        )
        nights = all_nights if open_main else [n for n in all_nights if blind.is_tuning(n)]
    for n in nights:
        if not blind.is_tuning(n) and not open_main:
            raise SystemExit(
                f"{n} is a main-sample night; refusing before the freeze "
                "(pass --open-main only after the preregistration section-11 amendment)"
            )
    primary, skipped = [], {"truncated": [], "no_irsa": [], "no_pids": []}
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
        elif not irsa_path(root, n).exists():
            skipped["no_irsa"].append(n)
        elif not (d / "pids.parquet").exists():
            skipped["no_pids"].append(n)
        else:
            primary.append(n)
    return primary, skipped


def build_coverage(root: Path, primary: list[str], cache: Path | None, rebuild: bool) -> pd.DataFrame:
    import pyarrow.parquet as pq

    if cache is not None and cache.exists() and not rebuild:
        cov_all = pq.read_table(cache).to_pandas()
        # Filter to the selected nights' pids so a superset cache can be
        # reused for subset runs (attribution checks); warn on big shortfalls.
        pidset = set()
        for n in primary:
            pf = root / "data" / "alerts" / n / "pids.parquet"
            if pf.exists():
                pidset.update(pq.read_table(pf, columns=["pid"]).column(0).to_pylist())
        cov_filt = cov_all[cov_all["pid"].isin(pidset)]
        frac = len(cov_filt) / max(1, len(pidset))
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
    img = images_cov.drop_duplicates("pid")[["pid", "obsjd_mid"]].sort_values("pid")
    pos = np.searchsorted(img["pid"].to_numpy(dtype=np.int64), flashes["pid"].to_numpy(dtype=np.int64))
    pids = img["pid"].to_numpy(dtype=np.int64)
    pos_clip = np.clip(pos, 0, len(pids) - 1)
    hit = (pos < len(pids)) & (pids[pos_clip] == flashes["pid"].to_numpy(dtype=np.int64))
    vals = img["obsjd_mid"].to_numpy(dtype=float)[pos_clip]
    return pd.Series(np.where(hit, vals, np.nan), index=flashes.index)


def prepare_flashes(flashes: pd.DataFrame, images_cov: pd.DataFrame) -> pd.DataFrame:
    """Attach image night/strata (union cols) and in_<region> flags once."""
    out = flashes.copy()
    out["jd_mid"] = _jd_mid_lookup(out, images_cov)
    membership = cov.classify_sightlines(
        out["ra"].to_numpy(dtype=float), out["dec"].to_numpy(dtype=float), out["jd_mid"].to_numpy(dtype=float)
    )
    for r in REGIONS:
        out[f"in_{r}"] = membership[r]
    prepared = ss.attach_flash_strata(out, images_cov, REGIONS[0], stratum_cols=UNION_STRATA)
    return prepared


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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=".", help="repo root containing data/")
    ap.add_argument("--nights", nargs="*", default=None,
                    help="nights to process (default: all primary tuning nights)")
    ap.add_argument("--tag", default="tuning_shadow", help="output tag -> results/<tag>_*.{csv,json}")
    ap.add_argument("--open-main", action="store_true",
                    help="allow main-sample nights (only after the preregistration freeze amendment)")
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
    ap.add_argument("--c2-all-tuning", action="store_true",
                    help="compute C2 neighbour counts over ALL primary tuning nights "
                         "even when --nights selects a subset (attribution check d)")
    ap.add_argument("--only-groups", default=None,
                    help="comma-separated group subset for the shadow grid (attribution runs)")
    ap.add_argument("--only-regions", default=None,
                    help="comma-separated region subset for the shadow grid")
    ap.add_argument("--no-template", action="store_true", help="skip template/per-year section")
    args = ap.parse_args(argv)

    t0 = time.time()
    root = Path(args.root)
    primary, skipped = select_primary_nights(root, args.nights, args.open_main)
    print(f"primary nights: {len(primary)}; skipped truncated={len(skipped['truncated'])} "
          f"no_irsa={len(skipped['no_irsa'])} no_pids={len(skipped['no_pids'])}", flush=True)
    if not primary:
        raise SystemExit("no primary nights selected")

    cache = Path(args.coverage_cache) if args.coverage_cache else None
    images_cov = build_coverage(root, primary, cache, args.rebuild_coverage)
    print(f"images: {len(images_cov)} from {images_cov['night'].nunique()} obsjd-nights", flush=True)

    alerts = root / "data" / "alerts"
    if args.c2_all_tuning:
        all_primary, _ = select_primary_nights(root, None, args.open_main)
        paths = [alerts / n / "oneoff.parquet" for n in all_primary if (alerts / n / "oneoff.parquet").exists()]
        print(f"C2 neighbour pass over ALL {len(paths)} primary tuning files (--c2-all-tuning)", flush=True)
    else:
        paths = [alerts / n / "oneoff.parquet" for n in primary if (alerts / n / "oneoff.parquet").exists()]
        print(f"C2 neighbour pass over {len(paths)} oneoff files"
              + ("" if args.open_main else " (tuning nights only: C2 isolation INCOMPLETE)"), flush=True)
    neigh = cuts.neighbour_counts_for_files(paths)

    if args.satlabel_dir is None and (root / "results" / "satlabels").is_dir():
        args.satlabel_dir = str(root / "results" / "satlabels")
        print(f"satlabels: using default dir {args.satlabel_dir}", flush=True)
    if args.astlabel_dir is None and (root / "results" / "astlabels").is_dir():
        args.astlabel_dir = str(root / "results" / "astlabels")
        print(f"astlabels: using default dir {args.astlabel_dir}", flush=True)


    import pyarrow.parquet as pq

    satinfo = {"nights_with_labels": 0, "matched_raw": 0}
    astinfo = {"nights_with_labels": 0, "matched_raw": 0}
    surv_parts, sample_parts, flows = [], [], []
    for n in primary:
        d = alerts / n
        irsa = cuts._irsa_for_night(root, n)
        if (d / "oneoff.parquet").exists():
            df = pq.read_table(d / "oneoff.parquet").to_pandas()
            survivors, flow = cuts.apply_cuts(df, irsa=irsa, night=n, neighbour_count=neigh)
            flows.append(flow)
            satlabel_path = (Path(args.satlabel_dir) / f"{n}.parquet") if args.satlabel_dir else None
            if satlabel_path is not None and satlabel_path.exists():
                lab = pq.read_table(satlabel_path).to_pandas()
                smap = dict(zip(lab["candid"], lab["satellite_match"]))
                cmap = dict(zip(lab["candid"], lab["sat_class"])) if "sat_class" in lab.columns else {}
                survivors["satellite_match"] = survivors["candid"].map(smap).fillna(False).astype(bool)
                survivors["sat_class"] = survivors["candid"].map(cmap).fillna("none")
                satinfo["nights_with_labels"] += 1
                satinfo["matched_raw"] += int(lab["satellite_match"].sum()) if "satellite_match" in lab.columns else 0
            astlabel_path = (Path(args.astlabel_dir) / f"{n}.parquet") if args.astlabel_dir else None
            if astlabel_path is not None and astlabel_path.exists():
                alab = pq.read_table(astlabel_path).to_pandas()
                amap = dict(zip(alab["candid"], alab["asteroid_now"]))
                survivors["asteroid_now"] = survivors["candid"].map(amap).fillna(False).astype(bool)
                astinfo["nights_with_labels"] += 1
                astinfo["matched_raw"] += int(alab["asteroid_now"].sum()) if "asteroid_now" in alab.columns else 0
            train_frame = df.assign(_c1=cuts._c1_mask(df)).loc[lambda x: x["_c1"]].drop(columns=["_c1"])
            survivors = cuts.label_groups(survivors, train_frame=train_frame)
            keep = [c for c in ("pid", "candid", "ra", "dec", "jd", "fid", "group", "ssdistnr", "magpsf", "sat_class", "asteroid_now", "asteroid_alert", "is_train", "satellite_match", "distpsnr1", "sgscore1", "neargaia") if c in survivors.columns]
            surv_parts.append(survivors[keep])
        if (d / "sample.parquet").exists():
            s = pq.read_table(d / "sample.parquet", columns=["pid", "ra", "dec", "fid", "magpsf"]).to_pandas()
            sample_parts.append(s)
        print(f"{n}: done", flush=True)

    survivors = pd.concat(surv_parts, ignore_index=True) if surv_parts else pd.DataFrame(
        columns=["pid", "ra", "dec", "fid", "group"])
    sample = pd.concat(sample_parts, ignore_index=True) if sample_parts else pd.DataFrame(
        columns=["pid", "ra", "dec", "fid"])
    survivors_prep = prepare_flashes(survivors, images_cov)
    sample_prep = prepare_flashes(sample, images_cov)

    groups: dict[str, pd.DataFrame] = {
        "all": survivors_prep,
        "asteroid": survivors_prep[survivors_prep["group"] == "asteroid"],
        "star": survivors_prep[survivors_prep["group"] == "star"],
        "train": survivors_prep[survivors_prep["group"] == "train"],
        "unexplained": survivors_prep[survivors_prep["group"] == "unexplained"],
        "excl_ast_star": survivors_prep[~survivors_prep["group"].isin(["asteroid", "star"])],
        "sample_all": sample_prep,
    }
    if (survivors_prep.get("group") == "satellite").any():
        groups["satellite"] = survivors_prep[survivors_prep["group"] == "satellite"]
        if "sat_class" in survivors_prep.columns:
            for cls in ("LEO", "MEO", "GEO"):
                sub = survivors_prep[(survivors_prep["group"] == "satellite") & (survivors_prep["sat_class"] == cls)]
                if len(sub):
                    groups[f"sat_{cls}"] = sub
    # Current-catalogue asteroid groups (present when astlabels were merged).
    # unexplained_old uses the alert-time ssdistnr label only;
    # unexplained_now additionally removes asteroid_now objects, i.e.
    # not(asteroid_now or asteroid_alert or star or train or satellite).
    # star here is the label_rules star mask (PS1 sgscore or neargaia),
    # recomputed from the kept columns; group=='unexplained' after the new
    # labelling equals unexplained_now.
    if "asteroid_now" in survivors_prep.columns:
        def _col(name):
            return survivors_prep[name] if name in survivors_prep.columns else pd.Series(False, index=survivors_prep.index)
        _ast_now = survivors_prep["asteroid_now"].fillna(False).astype(bool)
        _ast_alert = _col("asteroid_alert").fillna(False).astype(bool) if "asteroid_alert" in survivors_prep.columns else \
            ((pd.to_numeric(survivors_prep.get("ssdistnr"), errors="coerce") >= 0) &
             (pd.to_numeric(survivors_prep.get("ssdistnr"), errors="coerce") <= 10))
        _star = ((pd.to_numeric(survivors_prep.get("distpsnr1"), errors="coerce") >= 0) &
                 (pd.to_numeric(survivors_prep.get("distpsnr1"), errors="coerce") <= 1.5) &
                 (pd.to_numeric(survivors_prep.get("sgscore1"), errors="coerce") >= 0.5)) | \
                ((pd.to_numeric(survivors_prep.get("neargaia"), errors="coerce") >= 0) &
                 (pd.to_numeric(survivors_prep.get("neargaia"), errors="coerce") <= 1.5))
        _train = _col("is_train").fillna(False).astype(bool) if "is_train" in survivors_prep.columns else (survivors_prep["group"] == "train")
        _sat = _col("satellite_match").fillna(False).astype(bool) if "satellite_match" in survivors_prep.columns else (survivors_prep["group"] == "satellite")
        groups["asteroid_now"] = survivors_prep[_ast_now & ~_train & ~_sat]
        groups["asteroid_now_only"] = survivors_prep[_ast_now & ~_ast_alert & ~_train & ~_sat]
        groups["unexplained_old"] = survivors_prep[~_ast_alert & ~_star & ~_train & ~_sat]
        groups["unexplained_now"] = survivors_prep[~_ast_now & ~_ast_alert & ~_star & ~_train & ~_sat]

    rows = []
    combo = 0
    if args.only_groups:
        want_g = set(args.only_groups.split(","))
        groups = {k: v for k, v in groups.items() if k in want_g}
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
    group_counts = {k: int(len(v)) for k, v in groups.items()}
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
        "open_main": bool(args.open_main),
        "n_boot": args.n_boot,
        "seed": args.seed,
        "n_primary_nights": len(primary),
        "primary_nights_first_last": [primary[0], primary[-1]],
        "skipped": {k: v for k, v in skipped.items()},
        "n_images_cov": int(n_img),
        "n_obsjd_nights_in_cov": int(images_cov["night"].nunique()),
        "n_oneoff_rows_input": int(sum(pq.read_metadata(p).num_rows for p in paths)) if paths else 0,
        "n_survivors": int(len(survivors)),
        "n_survivors_dropped_no_image": int(len(survivors) - len(survivors_prep)),
        "n_sample_rows": int(len(sample)),
        "n_sample_dropped_no_image": int(len(sample) - len(sample_prep)),
        "survivors_per_image": float(len(survivors_prep) / n_img) if n_img else None,
        "group_counts_used": group_counts,
        "satlabels": {**satinfo, "satlabel_dir": args.satlabel_dir,
                      "satellite_fraction_of_survivors": float(len(groups.get("satellite", [])) / max(1, len(survivors_prep)))},
        "astlabels": {**astinfo, "astlabel_dir": args.astlabel_dir},
        "template": template_info,
        "group_counts_survivors_raw": (survivors["group"].value_counts().to_dict()
                                        if "group" in survivors.columns else {}),
        "sample_per_image": float(len(sample_prep) / n_img) if n_img else None,
        "image_area_share_by_ecl_band": {str(k): float(v) for k, v in area_by_band.items()},
        "flash_share_by_ecl_band": {g: {str(k): float(v) for k, v in d.items()} for g, d in flash_ecl.items()},
        "regions": REGIONS,
        "strata_base": list(BASE_STRATA),
        "strata_eclband": list(ECL_STRATA),
        "caveats": [
            "C2 isolation counted over selected nights only (incomplete before the freeze).",
            "Satellite group not labelled (no satellite_match yet); such flashes sit in unexplained/asteroid.",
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
