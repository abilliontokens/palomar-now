"""S03 dispute, S04 why ZTF."""
import numpy as np

from lib import *  # noqa: F401,F403


def s03_dispute(fig, ph):
    ax = full_ax(fig)
    title(ax, "The claim — and the dispute")
    card(ax, 0.6, 3.9, 7.4, 3.0)
    ax.text(0.95, 6.55, "Claimed: flashes avoid Earth's shadow", color=FG, fontsize=24, fontweight="bold", va="top")
    ax.text(0.95, 5.95, f"{V('claim_deficit_pct')} fewer inside the GEO umbra\n{V('claim_sigma_hemi')} (hemispheric expectation)\n{V('claim_sigma_coverage')} (sky-coverage expectation)",
            color=FG, fontsize=22, va="top", linespacing=1.5)
    card(ax, 8.2, 3.9, 7.2, 3.0)
    ax.text(8.55, 6.55, "Replication (Doherty)", color=FG, fontsize=24, fontweight="bold", va="top")
    ax.text(8.55, 5.95, f"{V('doherty_n_in')} in shadow, vs\n{V('doherty_exp_coverage_pct')} plate-coverage expectation\n{V('doherty_exp_hemi_pct')} hemispheric expectation",
            color=FG, fontsize=22, va="top", linespacing=1.5)
    card(ax, 0.6, 0.9, 14.8, 2.6, face="#1c1424", edge="#6e4a3a")
    ax.text(0.95, 3.2, "Critics", color=ORANGE, fontsize=24, fontweight="bold", va="top")
    ax.text(0.95, 2.6, "Emulsion defects may fake some transients. And the expected count hinges on plate weighting:\n"
                       f"only {V('watters_plates')} touch the geosynchronous shadow at all —\nso how plates are weighted decides the answer.",
            color=FG, fontsize=20, va="top", linespacing=1.4)


def s04_why_ztf(fig, ph):
    ax = full_ax(fig)
    title(ax, "Why re-run it on ZTF?")
    subtitle(ax, "Same telescope and site — digital camera — known answers")
    rows = [
        ("No emulsion", "A digital camera, with false flashes of its own."),
        ("Glints are real and known", f"{V('karpov_events')} glint events from {V('karpov_sats')} satellites;\n{V('karpov_single_sat_frac')} of isolated singles are satellite-related."),
        ("Catalogues exist", "Space-Track says where tracked objects were."),
        ("Pointings are recorded", "The expected in-shadow count can be computed\nfrom where the telescope actually looked."),
    ]
    y = 6.7
    for head, body in rows:
        card(ax, 0.6, y - 1.15, 8.6, 1.15)
        ax.text(0.95, y - 0.15, head, color=FG, fontsize=22, fontweight="bold", va="top")
        ax.text(0.95, y - 0.62, body, color=DIM, fontsize=18, va="top")
        y -= 1.4
    # schematic glint train
    card(ax, 9.6, 1.3, 5.8, 5.6)
    ax.text(9.9, 6.5, "A glint train (schematic)", color=FG, fontsize=20, fontweight="bold", va="top")
    xs = np.linspace(10.2, 14.8, 9); ys = 4.4 - 0.18 * (xs - 12.5)
    ax.plot(xs, ys, color=DIM, lw=1, ls="--", zorder=2)
    for i, (x, yy) in enumerate(zip(xs, ys)):
        on = ph * 10 > i
        ax.scatter([x], [yy], s=500, c=YELLOW if on else "#444", marker="*", zorder=3)
    ax.text(12.5, 2.2, "repeated flashes, one track,\none exposure", color=DIM, fontsize=17, ha="center")
