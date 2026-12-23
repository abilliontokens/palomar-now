import sys
from pathlib import Path
import numpy as np, pandas as pd
root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
import shadow_stat as ss
import run_shadow_test as R
primary, _ = R.select_primary_nights(root, None, False)
im = R.build_coverage(root, primary, root/"results/coverage_tuning_ast.parquet", False)
fl = pd.read_parquet(root/"results"/"final_all_survivors.parquet")
now = fl[fl["group"] == "unexplained"]
ast = fl[(fl["ast0"]) & (fl["group"] == "asteroid")]
star = fl[fl["group"] == "star"]
regs = ["umbra_42164", "dfs_42164", "umbra_26371", "umbra_16371", "placebo_p30_umbra_42164", "placebo_m30_umbra_42164"]
def r(frame, images, region):
    x = ss.within_night_ratio(images, frame, region, stratum_cols=R.ECL_STRATA, n_reps=10000, seed=3)
    return f"{x['R']:.3f} [{x['ci_lo']:.3f},{x['ci_hi']:.3f}] O={x['O']:.0f} E={x['E']:.0f} p={x['p_two_sided']:.4f} nights={x['n_nights']}"
rows = []
for band, fids in (("g+r", [1, 2]), ("i", [3])):
    ic = im[im["fid"].isin(fids)]
    for name, fr in (("unexplained_now", now), ("asteroid_now", ast), ("star", star)):
        f = fr[fr["fid"].isin(fids)]
        for reg in regs:
            rows.append((band, name, reg, len(f), r(f, ic, reg)))
for x in rows:
    print(*x, sep=" | ")
print("--- i band by year (umbra)")
for y in sorted(im.year.unique()):
    ic = im[(im.fid == 3) & (im.year == y)]
    if len(ic) == 0: continue
    f = now[(now.fid == 3) & (now.year == y)]
    print(y, "images", len(ic), "flashes", len(f), r(f, ic, "umbra_42164") if len(f) else "")
print("--- g+r by year (umbra)")
for y in sorted(im.year.unique()):
    ic = im[(im.fid != 3) & (im.year == y)]
    f = now[(now.fid != 3) & (now.year == y)]
    print(y, r(f, ic, "umbra_42164"))
# i-band concentration by night and rate
fi = now[now.fid == 3]
for fids, tag in (([3], "i"), ([1, 2], "g+r")):
    ic = im[im.fid.isin(fids)]
    f = now[now.fid.isin(fids)]
    n_in = ic["frac_umbra_42164"] > 0.5
    pin = set(ic.loc[n_in, "pid"])
    print(tag, "unexpl per image in-umbra images", f.pid.isin(pin).sum() / max(1, n_in.sum()), "outside", (~f.pid.isin(pin)).sum() / max(1, (~n_in).sum()),
          "n_in_images", int(n_in.sum()), "maglim in/out", ic.loc[n_in, "maglimit"].median(), ic.loc[~n_in, "maglimit"].median())
x = ss.within_night_ratio
ic = im[im.fid == 3]
st = []
for n, d in ic.groupby("night"):
    f = fi[fi.night == n]
    res = ss.within_night_ratio(d, f, "umbra_42164", stratum_cols=R.ECL_STRATA, n_reps=10, seed=1)
    st.append((n, res["O"], res["E"]))
st = pd.DataFrame(st, columns=["night", "O", "E"]); st["d"] = st.O - st.E
print(st.sort_values("d").head(8).to_string())
print("i nights", len(st), "with E>=5:", int((st.E >= 5).sum()), "of those O<E:", int(((st.E >= 5) & (st.O < st.E)).sum()))
