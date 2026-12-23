"""Control groups on the tuning nights (Section 3.7, method validation).

Input : results/<tag>_significance.csv (R, 95% night-bootstrap interval, O, E
        per group x band x region; within-night estimator, 255 nights).
Output: paper/figures/controls_<tag>.pdf|png

Shows R = O/E in the umbra and the fully dark shadow at 42,164 km for the
labelled control groups and the unexplained group, g+r sample.  The
expectations of Amendment 2, section F, are the shaded/dashed guides.
"""
import argparse

import numpy as np
import pandas as pd

from _style import C_BLUE, C_GREY, C_ORANGE, C_RED, RESULTS, plt, save

ap = argparse.ArgumentParser()
ap.add_argument("--tag", default="tuning_cal")
ap.add_argument("--band", default="gr")
args = ap.parse_args()

sig = pd.read_csv(RESULTS / f"{args.tag}_significance.csv")
sig = sig[sig.band == args.band]
groups = [
    ("train", "glint trains\n(expect DFS R < 0.25)"),
    ("sat_GEO", "GEO-matched satellites\n(expect DFS R < 0.5)"),
    ("star", "stars\n(expect R ≈ 1)"),
    ("asteroid_now", "known asteroids\n(expect R > 1)"),
    ("unexplained_now", "unexplained\n(primary sample)"),
]
fig, ax = plt.subplots(figsize=(6.4, 2.7))
ypos = np.arange(len(groups))[::-1]
for k, (reg, col, lab) in enumerate((("umbra_42164", C_BLUE, "umbra"), ("dfs_42164", C_RED, "fully dark shadow"))):
    for yi, (g, _) in zip(ypos, groups):
        r = sig[(sig.group == g) & (sig.region == reg)].iloc[0]
        yy = yi + (0.14 if k == 0 else -0.14)
        ax.plot([r.ci_lo, r.ci_hi], [yy, yy], color=col, lw=1.5)
        ax.plot(r.R, yy, "o", color=col, ms=4, label=lab if yi == ypos[0] else None)
        ax.text(max(r.ci_hi, r.R) + 0.03, yy, f"O={int(r.O):,}, E={r.E:,.0f}", fontsize=6, va="center", color=col)
ax.axvline(1, color="k", lw=0.7, ls="--")
ax.set_yticks(ypos)
ax.set_yticklabels([g[1] for g in groups])
ax.set_xlabel("R = O / E (95% night-bootstrap interval)")
ax.set_xlim(-0.05, 2.1)
ax.legend(loc="lower right")
fig.tight_layout()
save(fig, f"controls_{args.tag}")
