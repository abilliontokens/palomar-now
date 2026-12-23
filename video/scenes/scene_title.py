"""S01 title, S02 1950s flashes, S15 close."""
import numpy as np

from lib import *  # noqa: F401,F403


def s01_title(fig, ph):
    ax = full_ax(fig)
    starfield(ax, 300)
    # shadow disc motif, right side
    ax.add_patch(Circle((13.1, 4.2), 1.9, facecolor="#05070f", edgecolor=BLUE, lw=3, zorder=3))
    ax.add_patch(Circle((13.1, 4.2), 1.45, facecolor="none", edgecolor=GREEN, lw=2, zorder=3))
    ax.text(13.1, 4.2, "Earth's\nshadow", color=FG, fontsize=22, ha="center", va="center", zorder=4)
    title(ax, "Palomar Now", y=6.6, size=72)
    subtitle(ax, "Re-running the POSS-I shadow test on modern ZTF data", y=5.5, size=30)
    ax.text(0.6, 4.4, "Same telescope. Same shadow. New camera.", color=FG, fontsize=26, va="top")
    ax.text(0.6, 3.6, "Rough cut — the ZTF main-sample result is still pending\n(see the slide that says so).", color=ORANGE, fontsize=22, va="top")
    footnote(ax, "Every number in this video comes from video/values.json, checked against the paper.")


def s02_flashes(fig, ph):
    ax = full_ax(fig)
    title(ax, "1950s: flashes on photographic plates")
    subtitle(ax, "First Palomar Sky Survey — schematic plate, not a plate scan")
    card(ax, 0.6, 1.3, 9.2, 5.6)
    rng = np.random.default_rng(3)
    ax.scatter(rng.uniform(0.9, 9.5, 260), rng.uniform(1.6, 6.6, 260), s=14, c="white", alpha=0.8, zorder=3)
    # flashes blink in
    fx = np.array([2.2, 4.0, 5.6, 7.3, 8.8]); fy = np.array([5.9, 4.9, 3.4, 5.2, 2.5])
    for i, (x, y) in enumerate(zip(fx, fy)):
        on = ph * 6 > i
        ax.scatter([x], [y], s=900, c=YELLOW if on else "#444", alpha=0.95 if on else 0.4, marker="*", zorder=4)
    ax.text(5.2, 1.55, "star-like flashes, no modern counterpart", color=YELLOW, fontsize=19, ha="center")
    card(ax, 10.1, 1.3, 5.3, 5.6)
    ax.text(10.4, 6.35, "The claim", color=FG, fontsize=26, fontweight="bold", va="top")
    ax.text(10.4, 5.7, f"{V('telescope')} Oschin Schmidt\n"
                       f"{V('poss1_n_transients')} transients\non {V('poss1_n_plates')} plates\n\n"
                       "Some may be sunlight reflected\nfrom objects in orbit —\nbefore the first satellite flew.",
            color=FG, fontsize=21, va="top", linespacing=1.5)


def s15_close(fig, ph):
    ax = full_ax(fig)
    starfield(ax, 160)
    title(ax, "Two honest answers")
    card(ax, 0.6, 2.2, 7.2, 4.7)
    ax.text(0.95, 6.4, "POSS-I plates (measured)", color=GREEN, fontsize=25, fontweight="bold", va="top")
    ax.text(0.95, 5.7, f"Within-plate R = {V('poss1_R_primary')}\ninterval {V('poss1_R_primary_lo')}–{V('poss1_R_primary_hi')}\n\nThe deficit dissolves when each\nplate is expected to contribute\naccording to its own contents.",
            color=FG, fontsize=22, va="top", linespacing=1.5)
    card(ax, 8.2, 2.2, 7.2, 4.7)
    ax.text(8.55, 6.4, "ZTF (main sample)", color=ORANGE if pending("R_primary") else GREEN,
            fontsize=25, fontweight="bold", va="top")
    body = (f"R = {V('R_primary')}\n\nControls prove the test works\nwhere the answer is known.\nThe confirmatory number is\npending the single main run."
            if pending("R_primary") else
            f"R = {V('R_primary')}  [{V('R_primary_lo')}, {V('R_primary_hi')}]\n\n{V('verdict_q2')}")
    ax.text(8.55, 5.7, body, color=FG, fontsize=22, va="top", linespacing=1.5)
    footnote(ax, "Every number shown updates from video/values.json — checked against the paper before re-render.")
