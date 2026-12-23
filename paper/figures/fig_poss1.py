"""Q4: POSS-I O/E by expectation type (Section 4.4).

Inputs (all written by src/run_poss1.py):
  results/q4_poss1_primary.csv       R for each expectation, with plate-bootstrap CIs
  results/q4_poss1_sensitivity.csv   within-plate R under convention variants
  results/q4_poss1_shuffled_null.csv shuffled-plate-time null

(a) R = O/E for the same observed counts under five expectations; bars are
    95% plate-bootstrap intervals where the run computed them (markers only
    for the all-932-plate expectations).
(b) within-plate R under the sensitivity variants (O in brackets).
(c) observed within-plate R against the shuffled-plate-time null (median and
    95% range).
"""
import numpy as np
import pandas as pd

from _style import C_BLUE, C_GREY, C_ORANGE, C_RED, RESULTS, plt, save

p = pd.read_csv(RESULTS / "q4_poss1_primary.csv").set_index("region")
sens = pd.read_csv(RESULTS / "q4_poss1_sensitivity.csv")
null = pd.read_csv(RESULTS / "q4_poss1_shuffled_null.csv").set_index("region")

regions = [("umbra_42164", "umbra 42,164 km", C_BLUE), ("dfs_42164", "fully dark shadow", C_RED)]
rows = [
    ("within-plate (preregistered)", "R_primary", "boot_primary_ci_lo", "boot_primary_ci_hi"),
    ("area-weighted, 635 plates", "R_area_catalogue", "boot_area_catalogue_ci_lo", "boot_area_catalogue_ci_hi"),
    ("equal-plate, 635 plates", "R_equal_catalogue", "boot_equal_catalogue_ci_lo", "boot_equal_catalogue_ci_hi"),
    ("area-weighted, all 932 XE plates", "R_area_allplates", None, None),
    ("hemispheric", "R_hemispheric", "boot_hemispheric_ci_lo", "boot_hemispheric_ci_hi"),
]

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.55, 1.1, 0.8]})

ax = axs[0]
y0 = np.arange(len(rows))[::-1]
for j, (reg, lab, col) in enumerate(regions):
    for yi, (name, rc, lo, hi) in zip(y0, rows):
        yy = yi + (0.14 if j == 0 else -0.14)
        r = p.loc[reg, rc]
        if lo:
            ax.plot([p.loc[reg, lo], p.loc[reg, hi]], [yy, yy], color=col, lw=1.4)
        ax.plot(r, yy, "o", color=col, ms=3.8, label=lab if yi == y0[0] else None)
ax.axvline(1, color="k", lw=0.7, ls="--")
ax.set_yticks(y0)
ax.set_yticklabels([r[0] for r in rows])
ax.set_xlabel("R = O / E")
ax.set_xlim(0, 1.5)
ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.22), ncol=2, fontsize=6.5)
ax.set_title("(a) same counts, five expectations")

ax = axs[1]
vars_ = [("minus2h", "plate times −2 h"), ("plus2h", "plate times +2 h"), ("geocentric", "geocentric"),
         ("newut_exact_time", "NEW_UT exact time"), ("hundredths_mid", "hundredths-clock mid"),
         ("epoch_mismatch", "epoch mismatch")]
yv = np.arange(len(vars_) + 1)[::-1]
prim_o = {"umbra_42164": p.loc["umbra_42164", "O"], "dfs_42164": p.loc["dfs_42164", "O"]}
for j, (reg, lab, col) in enumerate(regions):
    off = 0.14 if j == 0 else -0.14
    ax.plot(p.loc[reg, "R_primary"], yv[0] + off, "o", color=col, ms=3.8)
    for yi, (v, _) in zip(yv[1:], vars_):
        row = sens[(sens.variant == v) & (sens.region == reg)].iloc[0]
        ax.plot(row.R_primary, yi + off, "o", color=col, ms=3.8)
labels = ["primary"] + [f"{lab}" for _, lab in vars_]
ax.set_yticks(yv)
ax.set_yticklabels(labels)
ax.axvline(1, color="k", lw=0.7, ls="--")
ax.set_xlim(0.8, 1.15)
ax.set_xlabel("within-plate R")
ax.set_title("(b) convention variants")

ax = axs[2]
for j, (reg, lab, col) in enumerate(regions):
    n = null.loc[reg]
    yy = 1 - j
    ax.plot([n.perm_q025, n.perm_q975], [yy, yy], color=C_GREY, lw=3, solid_capstyle="butt")
    ax.plot(n.perm_median, yy, "|", color="k", ms=8)
    ax.plot(n.R_obs_sparse, yy, "o", color=col, ms=4.5)
    ax.text(n.perm_q975 + 0.04, yy, f"{n.frac_le_obs:.2f}", fontsize=6.3, va="center")
ax.axvline(1, color="k", lw=0.7, ls="--")
ax.set_ylim(-0.6, 1.6)
ax.set_yticks([0, 1])
ax.set_yticklabels(["DFS", "umbra"])
ax.set_xlim(0.5, 1.7)
ax.set_xlabel("R")
ax.set_title("(c) vs shuffled null")

fig.tight_layout(w_pad=0.8)
save(fig, "poss1")
