"""How much the within-stratum expectation shrinks a deficit, and the ratio with that undone.

The flash density of a stratum is measured on all of its area, the shadow included. If flashes are
thinned by a factor q inside the region, a stratum with a fraction f of its area there has
E = N f with N already lowered, so R = q / (1 - (1 - q) f), which is closer to 1 than q
(proved in lean/PalomarNow/Estimator.lean). Here q is estimated directly: given the N flashes of a
stratum, the number inside is binomial with probability q f / (1 - f + q f); q solves the summed
score equation. Interval: night bootstrap, 10,000 resamples.
Output: results/attenuation.csv; then run src/attenuation_total.py for the total intervals. The preregistered statistic R is not changed by this.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_robustness as rr  # noqa: E402
import run_shadow_test as rst  # noqa: E402
import shape_check as sc  # noqa: E402

GRID = np.linspace(0.1, 2.5, 241)
REGION = "umbra_42164"
rows = []


def undo(name, agg, x, keys, n_boot=10_000):
    s = agg[["a", f"ar_{REGION}"]].join(x.groupby(keys).agg(N=(f"in_{REGION}", "size"), O=(f"in_{REGION}", "sum"))).fillna(0)
    s = s[(s["a"] > 0) & (s["N"] > 0)]
    f = (s[f"ar_{REGION}"] / s["a"]).to_numpy().clip(0, 1)
    N, O = s["N"].to_numpy(float), s["O"].to_numpy(float)
    _, night = np.unique(s.index.get_level_values("night").to_numpy(), return_inverse=True)
    score = np.empty((night.max() + 1, len(GRID)))
    for k, q in enumerate(GRID):
        score[:, k] = np.bincount(night, O - N * q * f / (1 - f + q * f))
    rng = np.random.default_rng(20261226)

    def root(tot):  # the score falls monotonically with q
        i = np.clip((tot > 0).sum(axis=1), 1, len(GRID) - 1)
        r = np.arange(len(tot))
        a, b = tot[r, i - 1], tot[r, i]
        return GRID[i - 1] + (GRID[i] - GRID[i - 1]) * a / (a - b)

    n = len(score)
    reps = np.concatenate([root(rng.multinomial(n, np.full(n, 1 / n), size=500).astype(float) @ score) for _ in range(n_boot // 500)])
    e = N * f
    q = float(root(score.sum(axis=0, keepdims=True))[0])
    rows.append({"sample": name, "O": O.sum(), "E": e.sum(), "R": O.sum() / e.sum(), "f_mean": (e * f).sum() / e.sum(),
                 "q": q, "q_lo": np.percentile(reps, 2.5), "q_hi": np.percentile(reps, 97.5)})
    print({k: (v if isinstance(v, str) else round(float(v), 4)) for k, v in rows[-1].items()}, flush=True)


keys = list(rst.ECL_STRATA) + ["night"]
u = pd.read_parquet(sc.OUT / "shape_main_unexplained.parquet")
r = pd.read_parquet(sc.OUT / "shape_main_reference.parquet")
ast = r[(r["kind"] == "asteroid") & r["seeing_px"].notna() & r["bimage"].notna()]
steps = (0.05, 0.10, 0.20, 0.30, 0.50)
for p in steps:
    u[f"p{p}"] = u["bimage"] >= sc.threshold(ast, u, p)
fl = pd.read_parquet(sc.OUT / "main_shadow_flashes.parquet", columns=[
    "candid", "pid", "ra", "dec", "jd", "fid", "sgscore1", "neargaia", "distpsnr1", "ssdistnr"])
fl = fl[fl["fid"].isin((1, 2))].merge(u[["candid"] + [f"p{p}" for p in steps]], on="candid", validate="1:1")
img = rr.Images(sc.OUT / "coverage_main_shadow.parquet", rst.select_primary_nights(sc.ROOT, None, True)[0], sc.ROOT, [],
                fl["pid"].to_numpy(), None)
F = rst.prepare_flashes(fl, img.flash_images)
agg = img.table.groupby(keys)[["a", f"ar_{REGION}"]].sum()
undo("main all", agg, F, keys)
undo("main too sharp", agg, F[~F["p0.05"]], keys)
for p in steps:
    undo(f"main p{p:.2f}", agg, F[F[f"p{p}"]], keys)
del F, fl, u, img, agg
original = sc._say


def capture(name, est, x, regions, n_boot):
    undo(name, est.agg, x, est.keys)
    return original(name, est, x, regions, n_boot)


sc._say = capture
sc.confirm(10_000)  # rewrites shape_tuning_confirm.csv with the same seeds
pd.DataFrame(rows).to_csv(sc.OUT / "attenuation.csv", index=False)
