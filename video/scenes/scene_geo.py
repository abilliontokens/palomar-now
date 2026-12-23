"""S05 shadow cone, S06 pointings sweep, S07 glint trains avoid shadow."""
import math

import numpy as np

from lib import *  # noqa: F401,F403

RE = 6371.0


def _cone_edge_deg(r_km):
    """Umbra edge angle theta at orbit radius r (paper eq. geometry); Sun at 1 AU."""
    alpha = math.asin((696000 - RE) / 1.496e8)
    # solve r sin t = R_E - r cos t tan(alpha)  (bisection)
    lo, hi = 0.0, math.radians(30)
    for _ in range(80):
        m = 0.5 * (lo + hi)
        f = r_km * math.sin(m) + r_km * math.cos(m) * math.tan(alpha) - RE
        if f > 0:
            hi = m
        else:
            lo = m
    return math.degrees(0.5 * (lo + hi))


def s05_cone(fig, ph):
    ax = full_ax(fig)  # 0..16 x 0..9, to scale: 0.55 units per Earth radius
    title(ax, "Earth's shadow cone at geosynchronous altitude", size=36)
    r_geo = 42164.0
    edge = _cone_edge_deg(r_geo)
    assert abs(edge - float(V("umb_edge_deg").rstrip("°"))) < 0.02, edge
    U = 0.5                       # data units per Earth radius
    ex, ey = 3.4, 4.15
    R = (r_geo / RE) * U          # GEO orbit radius on screen
    alpha = math.radians(float(V("cone_half_angle_deg").rstrip("°")))
    def half_at(x):               # cone half-width (units) at screen x
        d_re = (x - ex) / U
        return U * (1.0 - d_re * math.tan(alpha))
    x_end = ex + R + 1.4
    from matplotlib.patches import Polygon
    ax.add_patch(Polygon([(ex, ey + U), (x_end, ey + half_at(x_end)),
                          (x_end, ey - half_at(x_end)), (ex, ey - U)],
                         closed=True, facecolor="#0a0f22", edgecolor=BLUE, lw=2, zorder=2))
    for dy in (-1.4, -0.7, 0, 0.7, 1.4):
        ax.plot([ex - 3.1, ex - U - 0.1], [ey + dy * 1.3, ey + dy * U], color=ORANGE, lw=2, alpha=0.8, zorder=1)
    ax.text(ex - 3.0, ey + 2.3, "Sunlight", color=ORANGE, fontsize=20)
    ax.add_patch(Circle((ex, ey), U, facecolor="#2e6fd8", edgecolor="white", lw=1.5, zorder=4))
    ax.text(ex, ey, "Earth", color="white", fontsize=15, ha="center", va="center", zorder=5)
    th = np.linspace(0, 2 * np.pi, 300)
    ax.plot(ex + R * np.cos(th), ey + R * np.sin(th), color=DIM, lw=1.5, ls="--", zorder=2)
    a = math.radians(edge)
    ax.plot(ex + R * np.cos(np.linspace(-a, a, 80)), ey + R * np.sin(np.linspace(-a, a, 80)), color=BLUE, lw=6, zorder=3)
    a2 = math.radians(edge - 2.0)
    ax.plot(ex + R * np.cos(np.linspace(-a2, a2, 80)), ey + R * np.sin(np.linspace(-a2, a2, 80)), color="#05070f", lw=10, zorder=3, alpha=0.9)
    ang = math.radians(lerp(70, -35, ease(ph)))
    sx, sy = ex + R * np.cos(ang), ey + R * np.sin(ang)
    inside = abs(math.degrees(ang)) < edge
    ax.scatter([sx], [sy], s=700, c="#555" if inside else YELLOW, marker="D", zorder=6)
    ax.text(sx + 0.25, sy + 0.35, "satellite" if not inside else "in shadow: dark", color=FG, fontsize=17, zorder=6)
    ax.text(8.8, 7.3, f"GEO radius {V('geo_radius_km')}\n({V('geo_alt_km')} up, {V('earth_radius_re')})", color=FG, fontsize=19, va="top")
    ax.text(8.8, 6.2, f"Umbra edge {V('umb_edge_deg')}", color=BLUE, fontsize=19, va="top")
    ax.text(8.8, 5.55, f"cylinder {V('umb_edge_cyl_deg')} · Doherty cone {V('umb_edge_doherty_deg')}", color=DIM, fontsize=16, va="top")
    ax.text(8.8, 4.85, f"Fully dark shadow: ≥{V('dfs_inset_deg')} inside edge\n(closer than {V('dfs_edge_deg')})", color=GREEN, fontsize=19, va="top")
    ax.text(8.8, 3.7, f"Cone half-angle {V('cone_half_angle_deg')}\nReflective objects must go dark\ninside the cone.", color=FG, fontsize=18, va="top", linespacing=1.4)
    footnote(ax, "Side view to scale in Earth radii. Angles from values.json.")


def s06_sweep(fig, ph):
    ax = full_ax(fig)
    title(ax, "Pointings sweep through the shadow")
    subtitle(ax, "Sky view centred on the anti-solar point — schematic tiles")
    cx, cy = 8.0, 4.3
    ax.add_patch(Circle((cx, cy), 2.5, facecolor="#0a0f22", edgecolor=BLUE, lw=2.5, zorder=2))
    ax.add_patch(Circle((cx, cy), 2.5 * 6.43 / 8.43, facecolor="#05070f", edgecolor=GREEN, lw=2, zorder=2))
    ax.text(cx, cy, "shadow", color=FG, fontsize=18, ha="center", va="center", zorder=4)
    ax.text(cx, cy - 0.5, "fully dark core", color=GREEN, fontsize=14, ha="center", zorder=4)
    # survey tiles drifting; highlight overlaps. Phases quantised -> settle optimisation in builder.
    rng = np.random.default_rng(11)
    n = 26
    gx = rng.uniform(1.2, 13.5, n); gy = rng.uniform(2.2, 6.3, n)
    drift = (ph - 0.5) * 3.2
    for i, (x, y) in enumerate(zip(gx, gy)):
        xx = (x + drift + 0.4 * math.sin(i)) % 15.2 + 0.4
        d2 = (xx - cx) ** 2 + (y - cy) ** 2
        inside = d2 < 2.5 ** 2
        ax.add_patch(Rectangle((xx - 0.45, y - 0.45), 0.9, 0.9, facecolor=ORANGE if inside else "#1a2340",
                               edgecolor=ORANGE if inside else "#4a5a86", lw=1.2, alpha=0.55 if inside else 0.9, zorder=2))
    ax.text(0.6, 1.5, f"Umbra reaches {V('umb_edge_deg')} from the anti-solar axis; the dark core {V('dfs_edge_deg')}.", color=FG, fontsize=19)
    ax.text(0.6, 1.0, "We know every pointing, so the expected count comes from where ZTF actually looked.", color=DIM, fontsize=18)
    footnote(ax, "Tile size and positions are schematic; only the angular radii are measured.")


def s07_glint_train(fig, ph):
    ax = full_ax(fig)
    title(ax, "Glint trains avoid the shadow")
    subtitle(ax, "The same flashes must vanish in the dark core — schematic train, measured count")
    card(ax, 0.6, 1.6, 9.4, 5.2)
    # shadow region across the field
    ax.add_patch(Rectangle((5.2, 1.85), 3.6, 4.7, facecolor="#05070f", edgecolor=GREEN, lw=2, zorder=2))
    ax.text(7.0, 6.2, "fully dark shadow", color=GREEN, fontsize=17, ha="center", zorder=5)
    xs = np.linspace(1.2, 9.4, 12); ys = 3.0 + 0.32 * (xs - 1.2)
    ax.plot(xs, ys, color=DIM, lw=1, ls="--", zorder=3)
    for i, (x, y) in enumerate(zip(xs, ys)):
        in_shadow = 5.2 < x < 8.8
        lit = (not in_shadow) and ph * 13 > i
        ax.scatter([x], [y], s=650, c=YELLOW if lit else ("#2a2f44" if in_shadow else "#555"),
                   marker="*", zorder=4)
    ax.text(5.3, 1.95, "flashes die inside the shadow", color=DIM, fontsize=16, ha="center")
    card(ax, 10.3, 1.6, 5.1, 5.2)
    ax.text(10.65, 6.3, "On tuning nights (DFS)", color=FG, fontsize=22, fontweight="bold", va="top")
    ax.text(10.65, 5.6, f"Trains: {V('ctrl_train_dfs_OE')}\nobserved / expected\nR = {V('ctrl_train_dfs_R')}", color=FG, fontsize=24, va="top", linespacing=1.5)
    ax.text(10.65, 3.3, "Positive control:\nthe test sees a shadow\ndeficit where one must exist.", color=GREEN, fontsize=19, va="top", linespacing=1.4)
