"""Shadow-geometry sketch (Section 3.5).  Schematic, computed from stated constants.

(a) Side view in the plane containing the Sun-Earth line (units of the Earth
    radius; orbit radius 42,164 km = 6.62).  The umbra is the cone formed by a
    Sun of radius 696,000 km at 1 AU.  The arcs of the orbit sphere inside the
    umbra and inside the fully dark shadow (DFS, 2 deg inside the umbra edge)
    are marked.  The Sun is not drawn to scale.
(b) Sky view around the anti-solar point, to scale in degrees: umbra and DFS
    discs, one ZTF field, and the same-size placebo discs displaced along the
    ecliptic by the 12 offsets of the preregistered calibration.

No data files are read.  The numbers printed at the end are the ones quoted in
the text.
"""
import numpy as np
from matplotlib.patches import Circle, Rectangle, Wedge

from _style import C_BLUE, C_GREY, C_ORANGE, C_RED, C_SKY, plt, save

R_E = 6371.0
R_SUN = 696000.0
D_SUN = 149597870.7
R_ORB = 42164.0
DFS_MARGIN_DEG = 2.0

alpha = np.arcsin((R_SUN - R_E) / D_SUN)  # umbra cone half-angle
k = np.tan(alpha)


def edge_angle_deg(r):
    """Geocentric angle from the anti-solar axis at which the orbit sphere of
    radius r meets the umbra cone: r sin(t) = R_E - r cos(t) tan(alpha)."""
    phi = np.arctan(k)
    return np.degrees(np.arcsin((R_E / r) / np.sqrt(1 + k * k)) - phi)


theta_cone = edge_angle_deg(R_ORB)
theta_cyl = np.degrees(np.arcsin(R_E / R_ORB))
theta_dfs = theta_cone - DFS_MARGIN_DEG

fig = plt.figure(figsize=(6.8, 3.6))
ax = fig.add_axes([0.0, 0.34, 1.0, 0.62])
ax2 = fig.add_axes([0.07, 0.08, 0.9, 0.2])

# ---- (a) side view, units of R_E ------------------------------------------
ro = R_ORB / R_E
L = 8.0
xs = np.linspace(0, L, 100)
cone_half = 1 - xs * k
ax.fill_between(xs, -cone_half, cone_half, color="#d9d9d9", zorder=0, lw=0)
ax.plot(xs, cone_half, color=C_GREY, lw=0.6)
ax.plot(xs, -cone_half, color=C_GREY, lw=0.6)
ax.add_patch(Circle((0, 0), 1, fc=C_SKY, ec="k", lw=0.6, zorder=3))
ax.add_patch(Circle((0, 0), ro, fc="none", ec=C_GREY, ls="--", lw=0.7, zorder=1))
ax.add_patch(Wedge((0, 0), ro, -theta_cone, theta_cone, width=0.14, fc=C_ORANGE, ec="none", zorder=2))
ax.add_patch(Wedge((0, 0), ro, -theta_dfs, theta_dfs, width=0.14, fc=C_RED, ec="none", zorder=2.5))
for sgn in (1, -1):
    ax.plot([-3.0, 0], [sgn * 1.0, sgn * 1.0], color=C_ORANGE, lw=0.8)
ax.annotate("", xy=(-1.2, 0), xytext=(-3.2, 0), arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.0))
ax.text(-2.2, 0.28, "sunlight", ha="center", fontsize=7, color=C_ORANGE)
ax.text(0, 0, "Earth", ha="center", va="center", fontsize=7, zorder=4)

obs_ang = np.radians(10.0)
obs = np.array([np.cos(obs_ang), np.sin(obs_ang)])
tgt_ang = np.radians(theta_dfs * 0.4)
tgt = ro * np.array([np.cos(tgt_ang), np.sin(tgt_ang)])
ax.plot([obs[0], tgt[0]], [obs[1], tgt[1]], color="k", lw=0.8)
ax.plot(*obs, "o", color="k", ms=3, zorder=5)
ax.plot(*tgt, "*", color="k", ms=6, zorder=5)
ax.text(obs[0] + 0.1, obs[1] - 0.85, "Palomar", fontsize=6.5)
ax.text(tgt[0] - 0.35, tgt[1] + 0.3, "flash at orbit radius 42,164 km", fontsize=6.5, ha="right")
ax.text(ro + 0.3, ro * np.sin(np.radians(theta_cone)) + 0.45, f"umbra edge ±{theta_cone:.2f}°",
        color="#8a5a00", fontsize=6.5, ha="left")
ax.text(ro + 0.3, -ro * np.sin(np.radians(theta_cone)) - 0.9, f"fully dark shadow ±{theta_dfs:.2f}°",
        color=C_RED, fontsize=6.5, ha="left")
ax.text(3.2, -0.45, "umbra", fontsize=7, color=C_GREY)
ax.text(ro * np.cos(np.radians(28)) - 0.15, ro * np.sin(np.radians(28)) + 0.05,
        "orbit sphere (radius 42,164 km)", fontsize=6.3, color=C_GREY, ha="right")
ax.set_xlim(-3.4, 11.5)
ax.set_ylim(-2.4, 3.6)
ax.set_aspect("equal")
ax.axis("off")
ax.set_title("(a) side view, to scale in Earth radii (Sun not to scale)", fontsize=8, loc="left")

# ---- (b) sky view ----------------------------------------------------------
ax2.set_aspect("equal")
offsets = (-120, -90, -60, -45, -30, -20, 20, 30, 45, 60, 90, 120)
for off in offsets:
    ax2.add_patch(Circle((off, 0), theta_cone, fc="none", ec=C_GREY, ls=":", lw=0.8))
ax2.add_patch(Circle((0, 0), theta_cone, fc="#d9d9d9", ec=C_GREY, lw=0.8, zorder=1))
ax2.add_patch(Circle((0, 0), theta_dfs, fc="#f6c9b0", ec=C_RED, lw=0.8, zorder=2))
fov = 6.86
ax2.add_patch(Rectangle((-fov / 2, -fov / 2), fov, fov, fc="none", ec=C_BLUE, lw=1.0, zorder=3))
ax2.annotate("one ZTF field\n(6.9° × 6.9°)", xy=(fov / 2, -fov / 2), xytext=(9, 9.5), fontsize=6.5, va="bottom", ha="left",
             color=C_BLUE, arrowprops=dict(arrowstyle="-", color=C_BLUE, lw=0.6))
ax2.plot([0], [0], "+", color="k", ms=5, zorder=4)
ax2.text(-12, 9.5, "anti-solar point", fontsize=6.5, ha="center")
ax2.axhline(0, color=C_GREY, lw=0.4, zorder=0)
ax2.text(133, 10.5, "ecliptic →", fontsize=6.5, ha="right", color=C_GREY)
ax2.set_xlim(-135, 135)
ax2.set_ylim(-16, 16)
ax2.set_xticks([-120, -90, -60, -45, -30, -20, 0, 20, 30, 45, 60, 90, 120])
ax2.tick_params(axis="x", labelsize=6.5)
ax2.set_xlabel("ecliptic longitude offset from the anti-solar point (deg); dotted discs: the 12 placebo regions")
ax2.set_yticks([])
ax2.spines["left"].set_visible(False)
ax2.set_title("(b) sky view of the regions tested, to scale in degrees", fontsize=8, loc="left")

save(fig, "geometry")
print(f"cone half-angle alpha = {np.degrees(alpha):.4f} deg")
print(f"umbra edge at 42,164 km: cone {theta_cone:.3f} deg, cylinder {theta_cyl:.3f} deg, DFS {theta_dfs:.3f} deg")
