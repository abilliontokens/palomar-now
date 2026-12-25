"""Glint-labelled flashes per image by year against the number of tracked objects (Section 4.1).

Input : results/q4_glint_sim_inputs_flashes.csv, q4_glint_sim_inputs_images_by_year.csv (tuning
        nights), results/tracked_objects_by_year.csv (objects with a usable element set in July).
Output: paper/figures/glintrate.pdf|png
"""
import numpy as np
import pandas as pd

from _style import C_BLUE, C_GREEN, C_GREY, C_ORANGE, C_RED, RESULTS, plt, save

f = pd.read_csv(RESULTS / "q4_glint_sim_inputs_flashes.csv", usecols=["year", "is_train", "satellite_match", "sat_class"])
im = pd.read_csv(RESULTS / "q4_glint_sim_inputs_images_by_year.csv").groupby("year")["n_images"].sum()
obj = pd.read_csv(RESULTS / "tracked_objects_by_year.csv").set_index("year")["objects"]
fig, ax = plt.subplots(figsize=(6.0, 2.9))
for lab, m, c in (("matched to a low-orbit object (mostly chance)", f.satellite_match & (f.sat_class == "LEO"), C_BLUE),
                  ("matched to a geosynchronous object", f.satellite_match & (f.sat_class == "GEO"), C_RED),
                  ("glint-train member", f.is_train, C_ORANGE)):
    n = f[m].groupby("year").size().reindex(im.index).fillna(0)
    ax.errorbar(im.index, 1000 * n / im, yerr=1000 * np.sqrt(n) / im, marker="o", ms=3.5, lw=1.2, color=c, label=lab)
ax.set_ylabel("flashes per 1,000 images")
ax.set_xlabel("year")
ax.set_ylim(0)
b = ax.twinx()
b.plot(obj.index, obj / 1000, color=C_GREY, ls="--", lw=1.2, label="tracked objects (right axis)")
b.set_ylabel("tracked objects (thousands)")
b.set_ylim(0)
b.spines["right"].set_visible(True)
h, l = ax.get_legend_handles_labels()
h2, l2 = b.get_legend_handles_labels()
ax.legend(h + h2, l + l2, loc="upper left")
fig.tight_layout()
save(fig, "glintrate")
