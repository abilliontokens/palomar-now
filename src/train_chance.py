"""How many Q3 candidates sit in a >=3-point same-exposure line by chance?

The Tier-2 rule (three or more unexplained flashes of one exposure on one great circle within
5 arcsec) is applied to the real positions and to 20 null catalogues. In a null every unexplained
flash of the exposure is moved by 0.05 to 0.2 deg in a random direction: the density pattern of
the exposure stays, any true alignment at the arcsecond level is destroyed. Only exposures that
hold a DFS candidate count, and only DFS candidates are counted, as in the ranking.
Output: results/candidates/train_chance.csv (one row per catalogue) and, for the real one, the
number of candidates per line length and per exposure size.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dossier as D  # noqa: E402

STAR = "--starlike" in sys.argv  # only flashes as wide as star images (docs/shape_check.md)
rank = pd.read_csv("results/candidates/q3_ranking.csv", dtype={"night": str})
fl = pd.read_parquet("results/main_shadow_flashes.parquet", columns=["candid", "night", "ra", "dec", "jd", "group"],
                     filters=[("group", "==", "unexplained")])
fl["night"] = fl["night"].astype(str)
if STAR:
    star = pd.read_parquet("results/shape_main_flags.parquet", columns=["candid", "starlike"]).query("starlike")["candid"]
    fl, rank = fl[fl["candid"].isin(star)], rank[rank["candid"].isin(star)].reset_index(drop=True)
key = (fl["jd"] * 1e6).round().astype("int64")
fl = fl[key.isin(key[fl["candid"].isin(rank["candid"])])].reset_index(drop=True)
size = fl.groupby((fl["jd"] * 1e6).round().astype("int64"))["candid"].transform("size")
target_size = pd.Series(size.to_numpy(), index=fl["candid"]).reindex(rank["candid"])
bins = [0, 2, 10, 20, 50, 100, 10_000]


def count(frame, name):
    lab = D.same_exposure_trains(frame, rank["candid"].tolist())["labels"]
    n = pd.Series([lab[int(c)][0] for c in rank["candid"]], index=rank["candid"])
    by = (n >= 3).groupby(pd.cut(target_size, bins)).sum()
    return {"catalogue": name, **{f"in_line_{k}plus": int((n >= k).sum()) for k in (3, 4, 5, 6)},
            **{f"exposure_{b.left:.0f}_{b.right:.0f}": int(v) for b, v in by.items()}}, n


rows = []
row, real_n = count(fl, "real")
rows.append(row)
rng = np.random.default_rng(20261225)
for i in range(20):
    r, a = np.sqrt(rng.uniform(0.05**2, 0.2**2, len(fl))), rng.uniform(0, 2 * np.pi, len(fl))
    m = fl.copy()
    m["dec"] = fl["dec"] + r * np.sin(a)
    m["ra"] = (fl["ra"] + r * np.cos(a) / np.cos(np.radians(fl["dec"]))) % 360
    rows.append(count(m, f"null_{i}")[0])
out = pd.DataFrame(rows)
out.to_csv(f"results/candidates/train_chance{'_starlike' if STAR else ''}.csv", index=False)
num = out.drop(columns="catalogue")
print(pd.DataFrame({"real": num.iloc[0], "null_mean": num.iloc[1:].mean(), "null_sd": num.iloc[1:].std(), "null_max": num.iloc[1:].max()}).round(1).to_string())
big = real_n[real_n >= 5]
print(rank.set_index("candid").loc[big.index, ["rank", "night", "band"]].assign(n=big, exposure=target_size[big.index]).to_string())
small = real_n[(real_n >= 3) & (target_size <= 10)]
print("lines in exposures with <=10 flashes:", rank.set_index("candid").loc[small.index, ["rank", "night", "band"]].assign(n=small, exposure=target_size[small.index]).to_string())
