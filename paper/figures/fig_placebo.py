"""Placebo grid (Section 3.7 and Section 4.2).

Input : results/<tag>_calibration.csv  (written by run_shadow_test.calibration_rows;
        one row per group x band x region x offset) and results/<tag>_summary.json.
        Default tag ``tuning_cal`` = tuning nights, within-night estimator,
        12 placebo regions displaced along the ecliptic.
Output: paper/figures/placebo_<tag>.pdf|png

Rows: umbra and fully dark shadow at 42,164 km.  Columns: g+r (the primary
sample) and g+r+i.  Red = the shadow region (offset 0); blue = the placebo
regions; the dashed line is R = 1 and the shaded band is the mean +- 1 sd of
the placebo R values.  Annotated: sigma_sys and the calibrated significance.

For the main sample run  fig_placebo.py --tag main_cal  once the main run has
written results/main_cal_calibration.csv (same layout).
"""
import argparse

import numpy as np
import pandas as pd

from _style import C_BLUE, C_GREY, C_RED, RESULTS, plt, save

ap = argparse.ArgumentParser()
ap.add_argument("--tag", default="tuning_cal")
ap.add_argument("--group", default="unexplained_now")
args = ap.parse_args()

cal = pd.read_csv(RESULTS / f"{args.tag}_calibration.csv")
sig = pd.read_csv(RESULTS / f"{args.tag}_significance.csv")

fig, axs = plt.subplots(2, 2, figsize=(6.8, 4.3), sharex=True, sharey="row")
for i, (kind, rname, rtitle) in enumerate((("umbra", "umbra_42164", "umbra, 42,164 km"),
                                           ("dfs", "dfs_42164", "fully dark shadow, 42,164 km"))):
    for j, (band, btitle) in enumerate((("gr", "g + r (primary sample)"), ("gri", "g + r + i"))):
        ax = axs[i, j]
        d = cal[(cal.group == args.group) & (cal.band == band) & (cal.kind == kind)].sort_values("offset_deg")
        pl = d[d.offset_deg != 0]
        sh = d[d.offset_deg == 0].iloc[0]
        m, sd = pl.R.mean(), pl.R.std(ddof=1)
        ax.axhspan(m - sd, m + sd, color=C_BLUE, alpha=0.10, lw=0)
        ax.axhline(1, color="k", lw=0.7, ls="--")
        ax.errorbar(pl.offset_deg, pl.R, yerr=[pl.R - pl.ci_lo, pl.ci_hi - pl.R], fmt="o", ms=3,
                    color=C_BLUE, elinewidth=0.9, capsize=1.5)
        ax.errorbar([0], [sh.R], yerr=[[sh.R - sh.ci_lo], [sh.ci_hi - sh.R]], fmt="D", ms=5, color=C_RED,
                    elinewidth=1.4, capsize=2.5, zorder=5)
        s = sig[(sig.group == args.group) & (sig.band == band) & (sig.region == rname)].iloc[0]
        ax.text(0.98, 0.97,
                f"shadow R = {sh.R:.2f}\nplacebo mean {m:.2f}, sd {sd:.2f}\n"
                f"$\\sigma_{{sys}}$ = {s.sigma_sys:.3f}\nz = {s.z_calibrated:+.2f}, p = {s.p_calibrated:.2g}",
                transform=ax.transAxes, va="top", ha="right", fontsize=6.5)
        if i == 0:
            ax.set_title(btitle)
        if j == 0:
            ax.set_ylabel(f"R = O / E\n({rtitle})")
        if i == 1:
            ax.set_xlabel("placebo offset in ecliptic longitude (deg)")
        ax.set_xticks([-120, -90, -60, -30, 0, 30, 60, 90, 120])
        ax.set_ylim(0.2, 2.3)
fig.tight_layout()
save(fig, f"placebo_{args.tag}")
