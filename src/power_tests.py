"""Power tests for the shadow statistic (plan Phase 7, part 2).

Simulates flash catalogues over the REAL tuning-night image set:

- flashes per image ~ Poisson(rate depending on stratum), the rate
  estimated from the tuning nights' oneoff tables (counts per pid
  joined to images; stratum rates lightly shrunk to the global rate);
- positions uniform within the quadrant (bilinear in the corners);
- a planted in-region deficit ``d`` thins in-region flashes with
  probability ``d`` (0, 0.1, 0.2, 0.3, 0.5, 1.0).

For each deficit we measure how often the preregistered test rejects
(p < 0.0027, night bootstrap), and under no deficit how often the 95%
CI covers R = 1 (target ~95%).

Full-sample scaling: the tuning image set is replicated to the
projected full-sample image count (``--full-images``, default 67.5 M,
midpoint of the expected 60-75 M). Replicated runs use the exact
Poisson-thinning aggregate (per night x stratum, in-region counts are
Poisson with mean sum_i lambda_s f_i (1-d) and out-region counts
Poisson with mean sum_i lambda_s (1-f_i); this is algebraically the
same distribution as drawing every flash position, since only in/out
counts enter the statistic). Replicas get distinct pseudo-nights so
the night bootstrap has a realistic number of resampling units. An
analytic normal approximation (sigma_R from the null replicated runs;
power(d) = Phi(d/sigma_R - 3.0); d_80 = (3.0 + 0.842) * sigma_R) is
reported alongside, so the smallest detectable deficit can be read
off for any assumed full-sample flash count via sigma_R ~ 1/sqrt(E).

Note on rates: the oneoff tables are the loose ndethist<=2 positives,
not the C1-C7 survivors, so the assumed flash rate is an upper bound
on the confirmatory sample's rate. The analytic sigma_R scaling in
the report lets the reader recompute power for the true survivor
count once the cuts are frozen (that count may only be taken from
tuning nights before the freeze).

Usage (server, repo root)::

    nice -n 15 ionice -c3 .venv/bin/python src/power_tests.py \
        --data-root data --out-csv results/power_tests.csv
"""
from __future__ import annotations

import argparse
import math
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

import coverage as cov
import shadow_stat as ss

DEFICITS = (0.0, 0.1, 0.2, 0.3, 0.5, 1.0)


def load_tuning_images(data_root: Path):
    """Joined (IRSA x tuning-pid) image rows for tuning nights present."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import blind
    import pyarrow.parquet as pq

    pid_set = set()
    for night_dir in sorted((data_root / "alerts").glob("*")):
        if not blind.is_tuning(night_dir.name):
            continue
        f = night_dir / "pids.parquet"
        if f.exists():
            pid_set.update(pq.read_table(f, columns=["pid"]).column(0).to_pylist())
    pid_sorted = np.array(sorted(pid_set), dtype=np.int64)
    frames = []
    for irsa_file in sorted((data_root / "irsa_meta").glob("*.parquet")):
        table = pq.read_table(irsa_file)
        if table.num_rows == 0:
            continue
        frame = table.to_pandas()
        frame = frame[np.isin(frame["pid"].to_numpy(dtype=np.int64), pid_sorted)]
        if len(frame):
            frames.append(frame)
    if not frames:
        raise RuntimeError("no tuning images found (IRSA/pids not yet downloaded?)")
    return pd.concat(frames, ignore_index=True)


def tuning_stratum_rates(images_cov: pd.DataFrame, data_root: Path, shrink_images: float = 20.0):
    """Per-image oneoff rate by stratum from tuning nights' oneoff tables."""
    import blind
    import pyarrow.parquet as pq

    counts = pd.Series(dtype=np.int64)
    for night_dir in sorted((data_root / "alerts").glob("*")):
        if not blind.is_tuning(night_dir.name):
            continue
        f = night_dir / "oneoff.parquet"
        if not f.exists():
            continue
        col = pq.read_table(f, columns=["pid"]).column(0).to_pylist()
        c = pd.Series(col, dtype=np.int64).value_counts()
        counts = counts.add(c, fill_value=0)
    per_pid = images_cov["pid"].map(counts).fillna(0).to_numpy(dtype=float)
    global_rate = per_pid.sum() / max(len(per_pid), 1)
    rates = {}
    for key, idx in images_cov.groupby(list(ss.STRATUM_COLS)).groups.items():
        idx = np.asarray(sorted(idx))
        rates[key] = (per_pid[idx].sum() + shrink_images * global_rate) / (len(idx) + shrink_images)
    return rates, global_rate, int(per_pid.sum())


def _image_stratum_keys(images_cov):
    return list(zip(*[images_cov[c].tolist() for c in ss.STRATUM_COLS])) if len(images_cov) else []


def simulate_literal(cov_df, images_joint, rates, global_rate, region, deficit, rng):
    """One literal catalogue: Poisson counts, uniform in-quadrant positions."""
    keys = _image_stratum_keys(cov_df)
    lam = np.array([rates.get(k, global_rate) for k in keys])
    n_flash = rng.poisson(lam)
    img_idx = np.repeat(np.arange(len(cov_df)), n_flash)
    if len(img_idx) == 0:
        return pd.DataFrame(columns=["pid", f"in_{region}"])
    corners = np.stack(
        [
            cov._unit_from_radec(images_joint[f"ra{i}"].to_numpy(), images_joint[f"dec{i}"].to_numpy())
            for i in range(1, 5)
        ],
        axis=1,
    )[img_idx]
    u, v = rng.uniform(0, 1, len(img_idx)), rng.uniform(0, 1, len(img_idx))
    w = np.column_stack([u * v, (1 - u) * v, (1 - u) * (1 - v), u * (1 - v)])
    unit = np.einsum("nj,nji->ni", w, corners)
    unit /= np.linalg.norm(unit, axis=1, keepdims=True)
    ra = np.degrees(np.arctan2(unit[:, 1], unit[:, 0])) % 360.0
    dec = np.degrees(np.arcsin(np.clip(unit[:, 2], -1, 1)))
    jd_mid = cov_df["obsjd_mid"].to_numpy(dtype=float)[img_idx]
    in_region = cov.classify_sightlines(ra, dec, jd_mid)[region]
    if deficit > 0:
        keep = (~in_region) | (rng.uniform(size=len(img_idx)) >= deficit)
    else:
        keep = np.ones(len(img_idx), dtype=bool)
    return pd.DataFrame(
        {"pid": cov_df["pid"].to_numpy()[img_idx[keep]], f"in_{region}": in_region[keep]}
    )


def simulate_aggregated_stats(cov_df, rates, global_rate, region, deficit, rng, replicate=1):
    """Sufficient statistics from exact Poisson thinning over replicated set.

    Returns stats dict (see shadow_stat.build_sufficient_stats) for
    ``replicate`` copies of the tuning images, each copy with distinct
    pseudo-nights.
    """
    keys = _image_stratum_keys(cov_df)
    lam = np.array([rates.get(k, global_rate) for k in keys])
    frac = cov_df[f"frac_{region}"].to_numpy(dtype=float)
    area = cov_df["area_deg2"].to_numpy(dtype=float)
    nights, img_night = np.unique(cov_df["night"].to_numpy(), return_inverse=True)
    stratum_keys = sorted(set(keys))
    s_map = {k: i for i, k in enumerate(stratum_keys)}
    img_stratum = np.array([s_map[k] for k in keys])
    n_strata = len(stratum_keys)
    n_nights = len(nights) * replicate
    shape = (n_nights, n_strata)

    def cell_index(rep):
        return img_night * replicate + rep, img_stratum

    A = np.zeros(shape); AR = np.zeros(shape)
    mean_in = np.zeros(shape); mean_out = np.zeros(shape)
    for rep in range(replicate):
        ni, si = cell_index(rep)
        np.add.at(A, (ni, si), area)
        np.add.at(AR, (ni, si), area * frac)
        np.add.at(mean_in, (ni, si), lam * frac * (1.0 - deficit))
        np.add.at(mean_out, (ni, si), lam * (1.0 - frac))
    O = rng.poisson(mean_in).astype(float)
    N = O + rng.poisson(mean_out).astype(float)
    return {"nights": np.arange(n_nights), "stratum_keys": stratum_keys, "A": A, "AR": AR, "N": N, "O": O}



def run_power(data_root, region="umbra_42164", deficits=DEFICITS, n_sims=100, n_sims_full=30,
              boot_reps=2000, full_images=67_500_000, seed=20261222, limit_images=None,
              out_csv=None, do_literal=True, do_aggregated=True, flash_rate_per_image=None):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    images_joint = load_tuning_images(Path(data_root))
    if limit_images:
        images_joint = images_joint.iloc[:limit_images].reset_index(drop=True)
    cov_df = cov.compute_coverage(images_joint)
    # Align joined frame to coverage rows by pid (coverage drops
    # non-finite rows).
    images_joint = (
        images_joint.drop_duplicates("pid").set_index("pid").loc[cov_df["pid"]].reset_index()
    )
    rates, global_rate, n_oneoff = tuning_stratum_rates(cov_df, Path(data_root))
    if flash_rate_per_image is not None:
        # Rescale the (loose oneoff) stratum rates to a measured survivor
        # rate per image (e.g. from run_shadow_test.py), keeping the
        # stratum shape. global_rate becomes the assumed flash rate.
        scale = float(flash_rate_per_image) / global_rate if global_rate > 0 else 0.0
        rates = {k: v * scale for k, v in rates.items()}
        global_rate = float(flash_rate_per_image)
    frac_mean = float(np.average(cov_df[f"frac_{region}"], weights=cov_df["area_deg2"]))
    summary = {
        "region": region,
        "n_tuning_images": int(len(cov_df)),
        "n_tuning_nights": int(cov_df["night"].nunique()),
        "oneoff_rows_tuning": n_oneoff,
        "global_oneoff_per_image": float(global_rate),
        "area_weighted_region_frac": frac_mean,
        "coverage_seconds": time.time() - t0,
    }
    rows = []

    if do_literal:
        for d in deficits:
            hits = 0; covered = 0; rs = []
            for s in range(n_sims):
                flashes = simulate_literal(cov_df, images_joint, rates, global_rate, region, d, rng)
                res = ss.ratio_estimate(cov_df, flashes, region=region, n_boot=boot_reps,
                                        seed=int(rng.integers(1 << 30)))
                hits += bool(res["p_two_sided"] < 0.0027)
                covered += bool(res["ci_lo"] <= 1.0 <= res["ci_hi"])
                rs.append(res["R"])
            row = {"scale": "tuning_literal", "deficit": d, "n_sims": n_sims,
                   "power_p_lt_00027": hits / n_sims, "ci_coverage_R1": covered / n_sims,
                   "mean_R": float(np.nanmean(rs)), "sd_R": float(np.nanstd(rs))}
            rows.append(row); print(row, flush=True)

    if do_aggregated:
        replicate = max(1, int(round(full_images / max(len(cov_df), 1))))
        summary["replicate_factor"] = replicate
        summary["full_images_projected"] = replicate * len(cov_df)
        summary["full_expected_flashes"] = float(replicate * global_rate * len(cov_df))
        summary["full_expected_in_region"] = float(replicate * np.sum(
            np.array([rates.get(k, global_rate) for k in _image_stratum_keys(cov_df)])
            * cov_df[f"frac_{region}"].to_numpy(dtype=float)))
        null_rs = []
        for d in deficits:
            hits = 0; covered = 0; rs = []
            for s in range(n_sims_full):
                stats = simulate_aggregated_stats(cov_df, rates, global_rate, region, d, rng, replicate=replicate)
                res = ss.bootstrap_from_stats(stats, n_reps=boot_reps, seed=int(rng.integers(1 << 30)))
                hits += bool(res["p_two_sided"] < 0.0027)
                covered += bool(res["ci_lo"] <= 1.0 <= res["ci_hi"])
                rs.append(res["R"])
                if d == 0.0:
                    null_rs.append(res["R"])
            row = {"scale": "full_replicated_aggregated", "deficit": d, "n_sims": n_sims_full,
                   "power_p_lt_00027": hits / n_sims_full, "ci_coverage_R1": covered / n_sims_full,
                   "mean_R": float(np.nanmean(rs)), "sd_R": float(np.nanstd(rs))}
            rows.append(row); print(row, flush=True)
        if null_rs:
            sigma = float(np.nanstd(null_rs))
            summary["sigma_R_full_null"] = sigma
            summary["analytic_d80"] = float((3.0 + 0.8416212336) * sigma) if np.isfinite(sigma) else None
            summary["analytic_power"] = {
                str(d): float(0.5 * (1 + math.erf((d / sigma - 3.0) / math.sqrt(2)))) if sigma > 0 else None
                for d in deficits
            } if np.isfinite(sigma) and sigma > 0 else {}
    summary["total_seconds"] = time.time() - t0
    results = pd.DataFrame(rows)
    if out_csv:
        out = Path(out_csv); out.parent.mkdir(parents=True, exist_ok=True)
        results.to_csv(out, index=False)
        out.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2))
    summary["rows"] = rows
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-root", default=str(Path(__file__).resolve().parent.parent / "data"))
    ap.add_argument("--region", default="umbra_42164")
    ap.add_argument("--deficits", nargs="*", type=float, default=list(DEFICITS))
    ap.add_argument("--n-sims", type=int, default=100)
    ap.add_argument("--n-sims-full", type=int, default=30)
    ap.add_argument("--boot-reps", type=int, default=2000)
    ap.add_argument("--full-images", type=int, default=67_500_000)
    ap.add_argument("--limit-images", type=int, default=None)
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--out-csv", default=None)
    ap.add_argument("--no-literal", action="store_true")
    ap.add_argument("--no-aggregated", action="store_true")
    ap.add_argument("--flash-rate-per-image", type=float, default=None,
                    help="assumed flashes/image (rescales loose-oneoff stratum rates); default: measured loose rate")
    args = ap.parse_args(argv)
    summary = run_power(
        args.data_root, region=args.region, deficits=tuple(args.deficits),
        n_sims=args.n_sims, n_sims_full=args.n_sims_full, boot_reps=args.boot_reps,
        full_images=args.full_images, seed=args.seed, limit_images=args.limit_images,
        out_csv=args.out_csv, do_literal=not args.no_literal, do_aggregated=not args.no_aggregated,
        flash_rate_per_image=args.flash_rate_per_image,
    )
    print(json.dumps(summary, indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
