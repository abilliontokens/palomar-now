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
ECL_VARIANT_GROUPS = {"asteroid", "unexplained", "excl_ast_star", "sample_all", "all"}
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
        print(f"coverage: reusing cache {cache}", flush=True)
        return pq.read_table(cache).to_pandas()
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
    paths = [alerts / n / "oneoff.parquet" for n in primary if (alerts / n / "oneoff.parquet").exists()]
    print(f"C2 neighbour pass over {len(paths)} oneoff files"
          + ("" if args.open_main else " (tuning nights only: C2 isolation INCOMPLETE)"), flush=True)
    neigh = cuts.neighbour_counts_for_files(paths)

    import pyarrow.parquet as pq

    surv_parts, sample_parts, flows = [], [], []
    for n in primary:
        d = alerts / n
        irsa = cuts._irsa_for_night(root, n)
        if (d / "oneoff.parquet").exists():
            df = pq.read_table(d / "oneoff.parquet").to_pandas()
            survivors, flow = cuts.apply_cuts(df, irsa=irsa, night=n, neighbour_count=neigh)
            flows.append(flow)
            # C1-passing rows of this exposure-night as the train-labelling pool
            # (label_groups applies the Fink fink_rb pool internally).
            train_frame = df.assign(_c1=cuts._c1_mask(df)).loc[lambda x: x["_c1"]].drop(columns=["_c1"])
            survivors = cuts.label_groups(survivors, train_frame=train_frame)
            keep = [c for c in ("pid", "candid", "ra", "dec", "jd", "fid", "group", "ssdistnr") if c in survivors.columns]
            surv_parts.append(survivors[keep])
        if (d / "sample.parquet").exists():
            s = pq.read_table(d / "sample.parquet", columns=["pid", "ra", "dec", "fid"]).to_pandas()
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

    rows = []
    combo = 0
    for gname, gframe in groups.items():
        for region in REGIONS:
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
    results = pd.DataFrame(rows)

    results_dir = root / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    results.to_csv(results_dir / f"{args.tag}_shadow.csv", index=False)
    if flows:
        pd.concat(flows, ignore_index=True).to_csv(results_dir / f"{args.tag}_cutflow.csv", index=False)

    n_img = len(images_cov)
    group_counts = {k: int(len(v)) for k, v in groups.items()}
    # Ecliptic-band composition diagnostics (flashes inherit image band via pid).
    area_total = float(images_cov["area_deg2"].sum())
    area_by_band = (images_cov.groupby("ecl_band")["area_deg2"].sum() / area_total).round(4).to_dict()
    flash_ecl: dict[str, dict] = {}
    for gname in ("asteroid", "unexplained", "all", "sample_all"):
        gf = groups[gname]
        if len(gf) and "ecl_band" in gf.columns:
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
