"""Task-3 anatomy for unexplained_now (tuning nights only)."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
import blind, coverage as cov, shadow_stat as ss
import run_shadow_test as R

primary, _ = R.select_primary_nights(root, None, False)
assert all(blind.is_tuning(n) for n in primary)
images_cov = R.build_coverage(root, primary, root/"results/coverage_tuning_ast.parquet", False)
want = np.sort(images_cov["pid"].to_numpy(np.int64))
parts = []
for f in sorted({R.irsa_path(root, n) for n in primary}):
    t = pq.read_table(f, columns=["pid", "ra", "dec", "airmass"]).to_pandas()
    parts.append(t[t["pid"].isin(want)])
pos = pd.concat(parts).drop_duplicates("pid").set_index("pid").loc[images_cov["pid"]]
sun, _, _ = cov._sun_of_date(images_cov["obsjd_mid"].to_numpy(float))
unit = cov._unit_from_radec(pos["ra"].to_numpy(), pos["dec"].to_numpy())
images_cov["theta"] = np.degrees(np.arccos(np.clip(-np.einsum("ij,ij->i", unit, sun), -1, 1)))
images_cov["airmass"] = pos["airmass"].to_numpy()
p = root/"results"/"final_all_survivors.parquet"
if not p.exists():
    raise SystemExit("run chance script first (builds all_survivors.parquet)")
fl = pd.read_parquet(p)
fl = fl.merge(images_cov[["pid", "theta", "airmass"]].drop_duplicates("pid"), on="pid", how="left")
now = fl[fl["group"] == "unexplained"].copy()
print("unexplained_now", len(now), flush=True)

def within(mask, region="umbra_42164", images=None):
    return ss.within_night_ratio(images_cov if images is None else images, now[mask], region,
                                 stratum_cols=R.ECL_STRATA, n_reps=5000, seed=5)

rows = []
def add(name, mask, images=None):
    r = within(mask, images=images)
    rows.append({"split": name, "N": int(mask.sum()), **{k: r[k] for k in ("R", "ci_lo", "ci_hi", "O", "E")}})
# flash attributes (every image stays in the denominator)
add("all", np.ones(len(now), bool))
for lo, hi in [(-99, 16), (16, 18), (18, 19), (19, 20), (20, 99)]:
    add(f"magpsf[{lo},{hi})", ((now["magpsf"] >= lo) & (now["magpsf"] < hi)).to_numpy())
for f in sorted(now["fid"].dropna().unique()):
    add(f"fid={int(f)}", (now["fid"] == f).to_numpy())
# image attributes: restrict images and flashes to the same image subset
def add_img(name, img_mask):
    ic = images_cov[img_mask]
    add(name, now["pid"].isin(set(ic["pid"])).to_numpy(), images=ic)
th = images_cov["theta"]
for lo, hi in [(0, 30), (30, 181)]:
    add_img(f"theta[{lo},{hi})", (th >= lo) & (th < hi))
am = images_cov["airmass"]
qs = np.nanpercentile(am, [33.3, 66.6])
add_img("airmass_low", am <= qs[0]); add_img("airmass_mid", (am > qs[0]) & (am <= qs[1])); add_img("airmass_high", am > qs[1])
hr = ((images_cov["obsjd_mid"] + 0.5) % 1.0) * 24.0
for lo, hi in [(0, 4), (4, 6), (6, 8), (8, 10), (10, 24)]:
    add_img(f"UT[{lo},{hi})h", (hr >= lo) & (hr < hi))
res = pd.DataFrame(rows)
res.to_csv(root/"results"/"final_splits.csv", index=False)
print(res.to_string(), flush=True)

im = images_cov.copy()
cnt_now = now.groupby("pid").size()
cnt_sat = fl.loc[fl["group"] == "satellite"].groupby("pid").size()
im["n_now"] = im["pid"].map(cnt_now).fillna(0.0)
im["n_sat"] = im["pid"].map(cnt_sat).fillna(0.0)
by = im.groupby("year").agg(images=("pid", "size"), now=("n_now", "sum"), sat=("n_sat", "sum"))
by["now_per_img"] = by["now"]/by["images"]
by["sat_per_img"] = by["sat"]/by["images"]
by.to_csv(root/"results"/"final_rates_by_year.csv")
print(by.to_string(), flush=True)
gk = list(R.ECL_STRATA) + ["night"]
im["exp_now"] = im.groupby(gk)["n_now"].transform("sum") / im.groupby(gk)["area_deg2"].transform("sum") * im["area_deg2"]
im["tbin"] = np.digitize(im["theta"], [0, 10, 20, 30, 60, 90, 181]) - 1
prof = im.groupby("tbin").agg(obs=("n_now", "sum"), exp=("exp_now", "sum"))
prof["ratio"] = prof["obs"]/prof["exp"]
print(prof.to_string(), flush=True)
prof.to_csv(root/"results"/"final_theta_profile.csv")

# per-year within-night R for unexplained_now (umbra, DFS)
yr_rows = []
for region in ("umbra_42164", "dfs_42164"):
    for y in sorted(images_cov["year"].unique()):
        ic = images_cov[images_cov["year"] == y]
        sub = now[now["year"] == y]
        r = ss.within_night_ratio(ic, sub, region, stratum_cols=R.ECL_STRATA, n_reps=10000, seed=int(y))
        yr_rows.append({"region": region, "subset": str(y), "N": len(sub), **{k: r[k] for k in ("R", "ci_lo", "ci_hi", "O", "E", "p_two_sided", "n_nights")}})
        ic = images_cov[images_cov["year"] != y]
        sub = now[now["year"] != y]
        r = ss.within_night_ratio(ic, sub, region, stratum_cols=R.ECL_STRATA, n_reps=10000, seed=int(y))
        yr_rows.append({"region": region, "subset": f"loyo_{y}", "N": len(sub), **{k: r[k] for k in ("R", "ci_lo", "ci_hi", "O", "E", "p_two_sided", "n_nights")}})
yr = pd.DataFrame(yr_rows)
yr.to_csv(root/"results"/"final_unexplained_now_years.csv", index=False)
print(yr.to_string(), flush=True)
