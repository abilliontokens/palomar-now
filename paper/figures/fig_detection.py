"""Detection-rate curves (Section 4.1; Phase 7 part 1).

Inputs (tuning nights only, 319 of 320 sampled quadrant images):
  results/detection_rate_summary.csv           injection recall of our matched filter
  results/detection_rate_asteroid_summary.csv  alert-stream recall for known asteroids

(a) recall of our S/N >= 5 matched filter vs injected magnitude.
(b) the same recall vs (mag - image maglimit), inside vs outside the shadow.
(c) alert-stream recall of known asteroids (SkyBoT, primary sample) vs
    (m - maglimit), all images and inside vs outside the shadow.
Error bars are Wilson intervals from the summary files.
"""
import numpy as np
import pandas as pd

from _style import C_BLUE, C_GREY, C_ORANGE, C_RED, RESULTS, plt, save

s = pd.read_csv(RESULTS / "detection_rate_summary.csv")
a = pd.read_csv(RESULTS / "detection_rate_asteroid_summary.csv")


def sel(df, step, group, col="mag_bin"):
    d = df[(df.step == step) & (df.group == group)]
    return d.sort_values(col)


def band(ax, d, x, color, label, **kw):
    x = d[x].values
    ax.plot(x, d.frac.values, color=color, label=label, **kw)
    ax.fill_between(x, d.lo.values, d.hi.values, color=color, alpha=0.18, lw=0)


fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4))

ax = axs[0]
band(ax, sel(s, "recall_ours", "all"), "mag_bin", "k", "all (n = 1,276 per bin)", marker="o", ms=2.5)
band(ax, sel(s, "recall_ours", "fid1"), "mag_bin", C_BLUE, "g", ls="--")
band(ax, sel(s, "recall_ours", "fid2"), "mag_bin", C_RED, "r", ls="--")
ax.axvline(19.92, color=C_GREY, lw=0.6, ls=":")
ax.axvline(20.89, color=C_GREY, lw=0.6, ls=":")
ax.text(19.9, 0.04, "90%", ha="right", fontsize=6.5, color=C_GREY)
ax.text(20.93, 0.04, "50%", ha="left", fontsize=6.5, color=C_GREY)
ax.set_xlabel("injected magnitude")
ax.set_ylabel("recovery fraction")
ax.set_title("(a) our detector, injections")
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.1))
ax.set_ylim(-0.02, 1.04)

ax = axs[1]
din = sel(s, "recall_ours_shadow_in", "all")
dout = sel(s, "recall_ours_shadow_out", "all")
din = din[din.n >= 100]
dout = dout[dout.n >= 100]
band(ax, din, "mag_bin", C_RED, "in shadow (DFS + partial)", marker="o", ms=2.5)
band(ax, dout, "mag_bin", C_BLUE, "outside", marker="s", ms=2.5)
ax.set_xlim(-3, 2)
ax.set_xlabel("injected mag − image maglimit")
ax.set_title("(b) injections, in vs out of shadow")
ax.legend(loc="lower left")
ax.set_ylim(-0.02, 1.04)

ax = axs[2]
all_ = sel(a, "recall_alert_ast_by_dmag1", "all", "bin")
ain = sel(a, "recall_alert_ast_by_dmag1_shadow", "in", "bin")
aout = sel(a, "recall_alert_ast_by_dmag1_shadow", "out", "bin")
all_ = all_[(all_.bin >= -4) & (all_.bin <= 2)]
ain = ain[(ain.bin >= -4) & (ain.bin <= 2) & (ain.n >= 100)]
aout = aout[(aout.bin >= -4) & (aout.bin <= 2) & (aout.n >= 20)]
band(ax, all_, "bin", "k", "all (12,090 objects, primary)", marker="o", ms=2.5)
ax.plot(ain.bin, ain.frac, color=C_RED, ls="--", marker="o", ms=2, label="in shadow")
ax.plot(aout.bin, aout.frac, color=C_BLUE, ls="--", marker="s", ms=2, label="outside")
ax.axvline(-1.35, color=C_GREY, lw=0.6, ls=":")
ax.text(-1.3, 0.93, "50% at −1.35", fontsize=6.5, color=C_GREY)
ax.set_xlabel("asteroid m − image maglimit")
ax.set_title("(c) alert stream, known asteroids")
ax.legend(loc="lower left")
ax.set_ylim(-0.02, 1.04)

fig.tight_layout(w_pad=1.0)
save(fig, "detection")
