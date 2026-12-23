"""Satellite-matching calibration (Section 3.4).

The per-flash quantiles and the false-match / completeness numbers below are
transcribed from docs/satmatch_calibration.md (tables "Per-flash quantiles"
and "d_a tolerance sensitivity") and preregistration.md Amendment 1, item 4.
They were measured on the 72 tuning nights 2019-11-01 ... 2021-07-25 with the
Fink glint tracklets as the positive set (506 tracklets, 6,274 flashes; 299
"secure" tracklets).  The raw per-flash table lives on the server
(results/satmatch_calibration/), not in the repository, so the numbers are
typed in here once and checked against the documents.

(a) cross-track distance d_x quantiles per altitude class, "literal" set
    (any object within 0.5 deg) vs "secure" set (within 0.05 deg); the adopted
    thresholds are the secure p90.
(b) per-flash completeness on the secure set and per-flash false-match rate
    (tracklet times shifted by +-1 h and +-2 h), adopted thresholds.
"""
import numpy as np

from _style import C_BLUE, C_GREEN, C_GREY, C_ORANGE, C_RED, plt, save

classes = ["GEO", "MEO", "LEO"]
# arcsec: p50, p90, p99
secure = {"GEO": (3.2, 7.6, 10.7), "MEO": (13.4, 31.8, 65.4), "LEO": (30.4, 88.1, 93.4)}
literal = {"GEO": (3.2, 7.7, 12.7), "MEO": (14.0, 50.0, 798.0), "LEO": (394.0, 1807.0, 4500.0)}
adopted_dx = {"GEO": 7.6, "MEO": 31.8, "LEO": 88.1}
adopted_da = {"GEO": 49.0, "MEO": 82.0, "LEO": 580.0}
completeness = {"GEO": 89.0, "MEO": 89.5, "LEO": 89.8}  # per flash, %
false_flash = {"GEO": 0.02, "MEO": 0.13, "LEO": 2.1}  # per flash, %, +-1 h and +-2 h pooled

fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.6), gridspec_kw={"width_ratios": [1.5, 1]})

ax = axs[0]
x = np.arange(3)
w = 0.34
for off, data, col, lab in ((-w / 2 - 0.02, literal, C_GREY, "literal set (object within 0.5°)"),
                            (w / 2 + 0.02, secure, C_BLUE, "secure set (within 0.05°)")):
    for i, c in enumerate(classes):
        p50, p90, p99 = data[c]
        ax.bar(i + off, p99, width=w, color=col, alpha=0.25, lw=0)
        ax.bar(i + off, p90, width=w, color=col, alpha=0.55, lw=0)
        ax.bar(i + off, p50, width=w, color=col, alpha=1.0, lw=0)
    ax.bar(0, 0, color=col, label=lab)
for i, c in enumerate(classes):
    ax.plot([i + 0.02, i + 0.36], [adopted_dx[c]] * 2, color=C_RED, lw=1.6, zorder=5)
ax.plot([], [], color=C_RED, lw=1.6, label="adopted $d_x$ (secure p90)")
ax.set_yscale("log")
ax.set_xticks(x)
ax.set_xticklabels(classes)
ax.set_ylabel("cross-track distance (arcsec)")
ax.set_title("(a) per-flash $d_x$: p50 (dark), p90, p99 (light)")
ax.legend(loc="upper left", fontsize=6.3)
ax.set_ylim(1.5, 2.5e4)
for i, c in enumerate(classes):
    ax.text(i + 0.19, adopted_dx[c] * 1.25, f"{adopted_dx[c]:g}″", fontsize=6.3, color=C_RED, ha="center")

ax = axs[1]
ax.bar(x - 0.18, [completeness[c] for c in classes], width=0.34, color=C_GREEN)
ax.set_ylim(0, 100)
ax.set_ylabel("per-flash completeness, %", color=C_GREEN)
ax.set_xticks(x)
ax.set_xticklabels(classes)
ax2 = ax.twinx()
ax2.spines["right"].set_visible(True)
ax2.bar(x + 0.18, [false_flash[c] for c in classes], width=0.34, color=C_ORANGE)
ax2.set_yscale("log")
ax2.set_ylim(0.01, 10)
ax2.set_ylabel("per-flash false-match rate, %", color=C_ORANGE)
for i, c in enumerate(classes):
    ax.text(i - 0.18, completeness[c] + 1.5, f"{completeness[c]:.1f}", ha="center", fontsize=6.5)
    ax2.text(i + 0.18, false_flash[c] * 1.3, f"{false_flash[c]:g}", ha="center", fontsize=6.5)
ax.set_title("(b) adopted thresholds")

fig.tight_layout(w_pad=1.5)
save(fig, "satmatch")
