"""Unexplained flashes by readout channel, and the shadow ratio of the quiet and the noisy half.

Input : results/focal_plane_channels.csv, results/focal_plane_split.csv (src/focal_plane.py)
Output: paper/figures/focalplane.pdf|png
"""
import numpy as np
import pandas as pd

from _style import C_BLUE, C_GREY, C_ORANGE, C_RED, RESULTS, plt, save

c = pd.read_csv(RESULTS / "focal_plane_channels.csv")
s = pd.read_csv(RESULTS / "focal_plane_split.csv")
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw={"width_ratios": [1.7, 1]})
for col, colour, label in (("too_sharp", C_ORANGE, "too sharp"), ("starlike_5th", C_BLUE, "star-like, 5th percentile"),
                           ("starlike_50th", C_RED, "star-like, 50th percentile"), ("asteroid", C_GREY, "known asteroids")):
    a.step(c["rcid"], c[col], where="mid", color=colour, label=label, lw=1.1)
for x in c.loc[c["half"] == "noisy", "rcid"]:
    a.axvspan(x - 0.5, x + 0.5, color="0.93", lw=0, zorder=0)
a.axhline(1, color="k", lw=0.6, ls="--")
a.set(xlabel="readout channel (rcid)", ylabel="flashes per image area\n(camera mean = 1)", xlim=(-0.5, 63.5), ylim=(0, 5.8),
      title="(a) where on the camera the flashes fall")
a.legend(loc="upper left")
names = ["too sharp", "star-like 5th", "star-like 50th"]
for (nights, half), colour, marker, dy in ((("main", "quiet"), C_BLUE, "o", 0.24), (("main", "noisy"), C_ORANGE, "o", 0.08),
                                         (("tuning", "quiet"), C_BLUE, "s", -0.08), (("tuning", "noisy"), C_ORANGE, "s", -0.24)):
    t = s[(s["nights"] == nights) & (s["half"] == half)].set_index("sample").loc[names]
    y = np.arange(3)[::-1] + dy
    b.errorbar(t["R"], y, xerr=[t["R"] - t["ci_lo"], t["ci_hi"] - t["R"]], fmt=marker, ms=4, color=colour,
               mfc=colour if nights == "main" else "white", lw=1.1, label=f"{half}, {nights} nights")
b.axvline(1, color="k", lw=0.6, ls="--")
b.set(yticks=[2, 1, 0], yticklabels=["too sharp", "star-like\n5th", "star-like\n50th"], ylim=(-1.75, 2.5), xlim=(0.3, 1.4),
      xlabel="R = O / E (95% night bootstrap)", title="(b) shadow ratio by camera half")
b.legend(loc="lower center", ncol=2, fontsize=5.8, columnspacing=0.8, handletextpad=0.3)
fig.tight_layout()
save(fig, "focalplane")
