"""Secondary Q2 rows of the main sample that the main run did not print (paper table).

run_shadow_test.py gives the calibrated numbers for g+r and g+r+i at 42,164 km and the other
orbit radii for g+r+i only. This script applies the same within-night estimator (O and E add up
night by night, strata filter x maglimit bin x galactic band x ecliptic band x night) to the
stored flash table and image coverage, for g+r at every radius and for the i band alone.
Check: the g+r umbra row must equal the headline in results/main_shadow_summary.json.
Output: results/main_secondary.csv
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_robustness as rr  # noqa: E402

FLASHES, COVER = "results/main_shadow_flashes.parquet", "results/coverage_main_shadow.parquet"
PLACEBOS = [r for r in rr.REGION_NAMES if "placebo" in r]
REGIONS = ["umbra_42164", "dfs_42164", "umbra_26371", "umbra_16371", "umbra_8371"]
KEYS = ["fid", "magbin", "gal_band", "ecl_band", "night"]
SEED, N_BOOT = 20261222, 10_000

nights = set(pd.read_csv("results/main_shadow_cutflow.csv", usecols=["night"], dtype=str)["night"])
regions = REGIONS + PLACEBOS
fl = pq.read_table(FLASHES, columns=["pid", "candid", "group", "fid"] + [f"in_{r}" for r in regions],
                   filters=[("group", "==", "unexplained")]).to_pandas()
want = np.unique(fl["pid"].to_numpy(np.int64))
parts, image_rows = [], []
for batch in pq.ParquetFile(COVER).iter_batches(batch_size=1_000_000, columns=["pid", "area_deg2"] + KEYS + [f"frac_{r}" for r in regions]):
    d = batch.to_pandas()
    d["night"] = d["night"].astype(str)
    d = d[d["night"].isin(nights)]
    if not len(d):
        continue
    image_rows.append(d.loc[np.isin(d["pid"].to_numpy(np.int64), want), ["pid"] + KEYS])
    s = {"a": d["area_deg2"].to_numpy(float), **{r: d["area_deg2"].to_numpy(float) * d[f"frac_{r}"].to_numpy(float) for r in regions}}
    parts.append(pd.concat([d[KEYS].reset_index(drop=True), pd.DataFrame(s)], axis=1).groupby(KEYS).sum())
area = pd.concat(parts).groupby(level=KEYS).sum()
fl = fl.drop(columns="fid").merge(pd.concat(image_rows).drop_duplicates("pid"), on="pid", how="inner")

rows = []
for band, fids in (("gr", (1, 2)), ("i", (3,)), ("gri", (1, 2, 3))):
    g = fl[fl["fid"].isin(fids)]
    a = area[area.index.get_level_values("fid").isin(fids)]
    n = g.groupby(KEYS)[[f"in_{r}" for r in regions]].agg("sum").join(g.groupby(KEYS).size().rename("n"))
    t = a.join(n).fillna(0)
    res = {}
    for k, r in enumerate(regions):
        e = np.where(t["a"] > 0, t["n"] / t["a"] * t[r], 0.0)
        pn = pd.DataFrame({"o": t[f"in_{r}"].to_numpy(float), "e": e}, index=t.index).groupby(level="night").sum()
        res[r] = rr._bootstrap_pairs(pn["o"].to_numpy(), pn["e"].to_numpy(), N_BOOT, SEED + k, 500, len(t))
    cal = rr.calibrate(res["umbra_42164"], [res[p] for p in PLACEBOS])
    for r in REGIONS:
        rows.append({"band": band, "region": r, "n_flashes": len(g), "n_nights": res[r]["n_nights"],
                     **{c: res[r][c] for c in ("O", "E", "R", "ci_lo", "ci_hi", "p_two_sided")},
                     **(cal if r == "umbra_42164" else {})})
out = pd.DataFrame(rows)
out.to_csv("results/main_secondary.csv", index=False)
print(out.round(4).to_string())
p = json.load(open("results/main_shadow_summary.json"))["primary"]
r = out.iloc[0]
assert r["O"] == p["O"] and abs(r["E"] - p["E"]) < 1e-6, (r["O"], r["E"], p["O"], p["E"])
print("g+r umbra row equals the headline")
