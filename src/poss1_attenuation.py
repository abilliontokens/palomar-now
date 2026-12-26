"""Q4 with the shrinkage undone: the density ratio q on the POSS-I plates.

A plate with N transients and a share f of its area in the region is one stratum of the within-plate
expectation E = N f. A deficit lowers N as well, so R = q / (1 - (1 - q) f) per plate (proved in
lean/PalomarNow/Estimator.lean), and a plate wholly in the region has R = 1 for every q. Here q solves
sum(O - N q f / (1 - f + q f)) = 0 over the plates. Interval: 635 plates resampled 10,000 times, as for R.
Post hoc: found after the preregistered R was known. Output: results/q4_poss1_attenuation.csv and
results/q4_poss1_attenuation_plates.csv.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import poss1  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
REGIONS = ("umbra_42164", "dfs_42164")


def inside_probability(q, f):
    return q * f / (1 - f + q * f)


def solve_q(O, N, f, weights=None, steps=60):
    """q for each row of plate weights; 0 or inf at the bounds, nan if no plate is partly covered."""
    O, N, f = (np.asarray(v, dtype=float) for v in (O, N, f))
    use = (f > 0) & (f < 1) & (N > 0)
    w = np.ones((1, len(f))) if weights is None else np.atleast_2d(weights).astype(float)
    O, N, f, w = O[use], N[use], f[use], w[:, use]
    lo, hi = np.full(len(w), -14.0), np.full(len(w), 14.0)  # ln q
    for _ in range(steps):
        mid = (lo + hi) / 2
        score = (w * (O - N * inside_probability(np.exp(mid)[:, None], f))).sum(axis=1)
        lo, hi = np.where(score > 0, mid, lo), np.where(score > 0, hi, mid)
    q = np.exp((lo + hi) / 2)
    inside, total = w @ O, w @ N
    q = np.where(inside == 0, 0.0, np.where(inside == total, np.inf, q))
    return np.where(total == 0, np.nan, q)


def expected_ratio(q, N, f):
    """R of the within-plate test for a true density ratio q."""
    return float((N * inside_probability(q, f)).sum() / (N * f).sum())


def summarise(region, plates, n_boot=10_000, seed=0):
    f, N, O = (plates[c].to_numpy(dtype=float) for c in ("f", "N", "O"))
    rng = np.random.default_rng(seed)
    reps = solve_q(O, N, f, rng.multinomial(len(f), np.full(len(f), 1 / len(f)), size=n_boot))
    ok = ~np.isnan(reps)
    drop = [solve_q(np.delete(O, i), np.delete(N, i), np.delete(f, i))[0] for i in np.flatnonzero(f > 0)]
    E = N * f
    lo, mid, hi = np.quantile(reps[ok], [0.025, 0.5, 0.975], method="inverted_cdf")
    return {"region": region, "n_plates": int((f > 0).sum()), "n_partly": int(((f > 0) & (f < 1)).sum()),
            "O": O.sum(), "E": E.sum(), "R": O.sum() / E.sum(), "f_mean": (E * f).sum() / E.sum(),
            "q": solve_q(O, N, f)[0], "q_lo": lo, "q_median": mid, "q_hi": hi, "frac_undefined": 1 - ok.mean(),
            "frac_q_le_0p7": (reps[ok] <= 0.7).mean(), "R_if_q_0p7": expected_ratio(0.7, N, f),
            "q_drop_one_min": min(drop), "q_drop_one_max": max(drop)}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--catalogue", type=Path, default=ROOT / "data/poss1/VASCO-ML/data/vasco_catalog_v2.0.0.csv")
    args = ap.parse_args()
    cat = pd.read_csv(args.catalogue, usecols=["RA", "Dec", "Name"])
    times = pd.read_csv(ROOT / "results/poss1_plates.csv").set_index("plate")["jd_mid"]
    shares = pd.read_csv(ROOT / "results/q4_poss1_plate_fractions.csv").set_index("plate")
    rows, tables = [], []
    for region in REGIONS:
        t = pd.DataFrame({"f": shares[f"f_{region}"], "N": shares["n_transients"], "O": 0})
        for plate in t.index[t["f"] > 0]:
            c = cat[cat["Name"] == plate]
            mask = poss1.shadow_masks(c["RA"].to_numpy(), c["Dec"].to_numpy(), times[plate], orbit_radius_km=42164.0)
            t.loc[plate, "O"] = int(mask[region].sum())
        rows.append(summarise(region, t))
        tables.append(t[t["f"] > 0].assign(region=region, E=lambda d: d["N"] * d["f"]).reset_index())
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results/q4_poss1_attenuation.csv", index=False)
    pd.concat(tables)[["region", "plate", "f", "N", "O", "E"]].to_csv(
        ROOT / "results/q4_poss1_attenuation_plates.csv", index=False)
    print(out.T.to_string())


if __name__ == "__main__":
    main()
