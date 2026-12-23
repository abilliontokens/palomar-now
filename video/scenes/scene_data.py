"""S08 data, S09 cut-flow, S10 families."""
from lib import *  # noqa: F401,F403

CUT_LABELS = [
    ("cf_c1_out", "C1 first detection"), ("cf_c2_out", "C2 isolated"),
    ("cf_c3_out", "C3 real-bogus"), ("cf_c4_out", "C4 clean pixels"),
    ("cf_c5_out", "C5 star-like shape"), ("cf_c6_out", "C6 cosmic-ray locus"),
    ("cf_c7_out", "C7 image quality"),
]


def s08_data(fig, ph):
    ax = full_ax(fig)
    title(ax, "The data — and a sealed main sample")
    subtitle(ax, "Tuned blind, then frozen, then run once")
    boxes = [
        ("ZTF alerts", "public UW nightly archive\none-off candidates"),
        ("IRSA metadata", "corners · exposure · filter · depth\nfor every image that could alert"),
        ("Satellites", "Space-Track TLEs + SATCAT\nsnapshots by day"),
        ("Asteroids & stars", "MPC catalogue via kete\nPS1 + Gaia positions"),
    ]
    x = 0.6
    for head, body in boxes:
        card(ax, x, 4.2, 3.55, 2.3)
        ax.text(x + 0.3, 6.15, head, color=FG, fontsize=21, fontweight="bold", va="top")
        ax.text(x + 0.3, 5.55, body, color=DIM, fontsize=16, va="top", linespacing=1.4)
        if x < 12:
            ax.annotate("", xy=(x + 3.7, 5.35), xytext=(x + 3.55, 5.35),
                        arrowprops=dict(arrowstyle="->", color=FG, lw=2))
        x += 3.85
    card(ax, 0.6, 1.5, 7.2, 2.2, face="#14251c", edge="#2e7a5c")
    ax.text(0.95, 3.35, "Tuning sample (unsealed)", color=GREEN, fontsize=23, fontweight="bold", va="top")
    ax.text(0.95, 2.8, f"{V('n_tuning_nights')} primary nights\n{V('night_range_tuning')}  ·  about 10% of nights", color=FG, fontsize=20, va="top", linespacing=1.4)
    card(ax, 8.2, 1.5, 7.2, 2.2, face="#241a10", edge="#7a5a2e")
    ax.text(8.55, 3.35, "Main sample (sealed)", color=ORANGE, fontsize=23, fontweight="bold", va="top")
    ax.text(8.55, 2.8, "Cuts frozen before opening.\nOpened once, for one confirmatory test.", color=FG, fontsize=20, va="top", linespacing=1.4)


def s09_cutflow(fig, ph):
    ax = full_ax(fig)
    title(ax, "Cutting to one-off flashes")
    subtitle(ax, "Seven frozen cuts — every removal recorded")
    labels = [V("n_loose_tuning") + " loose"] + [V(k) for k, _ in CUT_LABELS]
    names = ["start"] + [n for _, n in CUT_LABELS]
    vals = [num("n_loose_tuning")] + [num(k) for k, _ in CUT_LABELS]
    import math as _m
    ymax = _m.log10(vals[0])
    for i, (nm, lab, v) in enumerate(zip(names, labels, vals)):
        shown = ph * 12 > i + 1
        x = 0.7 + i * 1.95
        h = 3.5 * (v / vals[0]) if shown else 0.05
        ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
            (x, 1.7), 1.55, max(h, 0.05), facecolor=BLUE if i else GREY,
            edgecolor="white", lw=0.8, zorder=2))
        ax.text(x + 0.78, 1.5, nm, color=FG, fontsize=13, ha="center", va="top")
        if shown:
            ax.text(x + 0.78, 1.7 + max(h, 0.05) + 0.12, lab.split()[0], color=FG, fontsize=15, ha="center", fontweight="bold")
    ax.text(0.7, 6.9, f"C3 removes {V('cf_c3_removed_pct')} of what reaches it — and keeps only {V('train_retention_c3')} of known train members,",
            color=FG, fontsize=20, va="top")
    ax.text(0.7, 6.5, f"against {V('asteroid_retention_c3')} of known asteroids.  C5 removes {V('cf_c5_removed_pct')}.", color=FG, fontsize=20, va="top")
    ax.text(0.7, 0.62, f"Survivors: {V('cf_survivors')}  ·  {V('survivors_per_image')} per image  (linear scale, from {V('n_loose_tuning')})", color=DIM, fontsize=18)


def s10_families(fig, ph):
    ax = full_ax(fig)
    title(ax, "What the survivors are")
    subtitle(ax, "Labelled in priority order: train → satellite → asteroid → star → unexplained")
    groups = [
        ("asteroid", "grp_asteroid_pct", "grp_asteroid_n", BLUE),
        ("unexplained", "grp_unexplained_pct", "grp_unexplained_n", ORANGE),
        ("satellite", "grp_satellite_pct", "grp_satellite_n", RED),
        ("star", "grp_star_pct", "grp_star_n", GREEN),
        ("train", "grp_train_pct", "grp_train_n", YELLOW),
    ]
    y = 6.6
    maxn = max(num(k) for _, _, k, _ in groups)
    for name, pk, nk, colour in groups:
        frac = num(nk) / maxn
        w = 9.5 * frac if ph > 0.05 else 9.5 * frac * ph * 20
        ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
            (2.6, y - 0.55), max(w, 0.02), 0.55, facecolor=colour, edgecolor="none", zorder=2))
        ax.text(2.45, y - 0.28, name, color=FG, fontsize=20, ha="right", va="center")
        ax.text(2.6 + w + 0.15, y - 0.28, f"{V(pk)}  ({V(nk)})", color=FG, fontsize=18, va="center")
        y -= 0.95
    ax.text(0.6, 1.2, f"The unexplained group is where an unknown population could hide: {V('grp_unexplained_n')} flashes, {V('grp_unexplained_pct')}.",
            color=FG, fontsize=20)
    ax.text(0.6, 0.75, "Most of the satellite label is chance coincidence — the next scene is how we know.", color=DIM, fontsize=18)
