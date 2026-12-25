"""Where the unexplained flashes of the fully dark shadow lie on the sky (Section 4.3).

Input : results/candidates/q3_summary.csv.  Output: paper/figures/skymap.pdf|png
The shadow follows the anti-solar point along the ecliptic through the year.
"""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from _style import C_BLUE, C_GREY, C_ORANGE, C_RED, RESULTS, plt, save

d = pd.read_csv(RESULTS / "candidates" / "q3_summary.csv")


def xy(ra, dec):
    return -(np.radians((np.asarray(ra, float) + 180) % 360 - 180)), np.radians(np.asarray(dec, float))


fig, ax = plt.subplots(figsize=(6.6, 3.5), subplot_kw={"projection": "mollweide"})
hit = d.cosmic_ray_or_artifact == "likely"
ax.scatter(*xy(d.ra[hit], d.dec[hit]), s=1.0, color=C_GREY, alpha=0.35, lw=0, rasterized=True, label=f"too sharp, probably detector hits ({hit.sum():,})")
ax.scatter(*xy(d.ra[~hit], d.dec[~hit]), s=2.2, color=C_BLUE, alpha=0.6, lw=0, rasterized=True, label=f"star-like ({(~hit).sum():,})")
for frame, col, lab in (("barycentrictrueecliptic", C_ORANGE, "ecliptic"), ("galactic", "k", "Galactic plane")):
    c = SkyCoord(np.linspace(0, 360, 721), np.zeros(721), unit="deg", frame=frame).icrs
    x, y = xy(c.ra.deg, c.dec.deg)
    k = np.argsort(x)
    ax.plot(x[k], y[k], color=col, lw=0.9, label=lab)
ax.scatter(*xy([358.303, 307.956, 121.538], [-3.970, -24.965, 15.877]), marker="*", s=70, color=C_RED, edgecolors="k", lw=0.4, zorder=5, label="evenly spaced lines")
ax.set_xticks(np.radians([-120, -60, 0, 60, 120]))
ax.set_xticklabels(["120°", "60°", "0°", "300°", "240°"])
ax.grid(alpha=0.3)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.03), ncol=3, fontsize=7, markerscale=2, frameon=False)
save(fig, "skymap")
