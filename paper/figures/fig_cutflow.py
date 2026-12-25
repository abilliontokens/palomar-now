"""Cut-flow funnel on the tuning nights (Section 3.2).

Input : results/tuning_final_cutflow.csv (night x filter x cut counts, 249
        tuning nights with images; written by src/cuts.py via run_shadow_test.py).
Output: paper/figures/cutflow.pdf|png and cutflow_table.csv (the numbers).

For the main sample, rerun with ``--tag main_shadow`` once
results/main_shadow_cutflow.csv exists (same column layout).
"""
import argparse

import numpy as np
import pandas as pd

from _style import C_BLUE, C_ORANGE, C_RED, RESULTS, FIG_DIR, plt, save

ap = argparse.ArgumentParser()
ap.add_argument("--tag", default="tuning_final")
ap.add_argument("--out", default="cutflow")
args = ap.parse_args()

d = pd.read_csv(RESULTS / f"{args.tag}_cutflow.csv")
d = d[~d.truncated.astype(bool)]  # primary analysis excludes truncated nights
# IRSA image metadata ends on 2026-10-25: later nights have no images and lose every row at C5
d = d[d.night.astype(int) <= 20261025]
stages = ["start", "C1", "C2", "C3", "C4", "C5", "C6", "C7"]
labels = {
    "start": "Loose one-offs\n(positive, ndethist ≤ 2 kept)",
    "C1": "C1  positive, ndethist = 1",
    "C2": "C2  isolated within 1.5″",
    "C3": "C3  real/bogus (drb ≥ 0.5, else rb ≥ 0.55)",
    "C4": "C4  nbad = 0, mindtoedge ≥ 20 px",
    "C5": "C5  point-like (0.6–1.6 × seeing), elong ≤ 1.5",
    "C6": "C6  not on cosmic-ray / residual locus",
    "C7": "C7  IRSA infobits = 0",
}
fidname = {1: "g", 2: "r", 3: "i"}
tot = d.groupby("cut", sort=False)[["n_removed", "n_out"]].sum().loc[stages]
byf = d.groupby(["cut", "fid"])["n_out"].sum().unstack().loc[stages]
tot.to_csv(FIG_DIR / f"{args.out}_table.csv")

fig, ax = plt.subplots(figsize=(6.6, 3.5))
y = np.arange(len(stages))[::-1]
left = np.zeros(len(stages))
for fid, col in ((1, C_BLUE), (2, C_RED), (3, C_ORANGE)):
    v = byf[fid].values.astype(float)
    ax.barh(y, v / 1e6, left=left, color=col, height=0.7, label=f"{fidname[fid]} band")
    left += v / 1e6
prev = None
for yi, s in zip(y, stages):
    n = tot.loc[s, "n_out"]
    rem = tot.loc[s, "n_removed"]
    txt = f"{n:,.0f}"
    if s != "start":
        txt += f"   (−{rem:,.0f}; {100 * rem / (n + rem):.1f}% of previous)"
    ax.text(n / 1e6 + tot.loc["start", "n_out"] / 1e6 * 0.0125, yi, txt, va="center", fontsize=6.8)
ax.set_yticks(y)
ax.set_yticklabels([labels[s] for s in stages])
ax.set_xlabel("flashes remaining (millions)")
ax.set_xlim(0, tot.loc["start", "n_out"] / 1e6 * 1.58)
ax.legend(loc="lower right")
nn = d.night.nunique()
ax.set_title(
    f"Cut-flow on {nn:,} {'main-sample' if 'main' in args.tag else 'primary tuning'} nights "
    f"({int(tot.loc['start', 'n_out']):,} → {int(tot.loc['C7', 'n_out']):,})"
)
save(fig, args.out)
