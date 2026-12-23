"""S11 controls, S12 POSS-I result, S13 ZTF placeholder, S14 limitations."""
from lib import *  # noqa: F401,F403


def _forest_ax(ax, x0, y0, w, h):
    ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
        (x0, y0), w, h, facecolor="#111830", edgecolor="#3a466e", lw=1.2, zorder=1))
    x1 = x0 + w
    def X(r):
        return x0 + w * (r / 1.6)
    ax.plot([X(1.0), X(1.0)], [y0, y0 + h], color=FG, lw=2, zorder=2)
    ax.text(X(1.0), y0 + h + 0.12, "R = 1, no shadow effect", color=FG, fontsize=16, ha="center")
    return X


def s11_controls(fig, ph):
    ax = full_ax(fig)
    title(ax, "Controls: right where the answer is known")
    subtitle(ax, "Tuning nights, GEO umbra, g+r — R = observed / expected")
    X = _forest_ax(ax, 3.4, 1.5, 11.6, 4.9)
    rows = [
        ("glint trains", "ctrl_train_umbra_R", "ctrl_train_umbra_lo", "ctrl_train_umbra_hi", RED, "expect ≪ 1"),
        ("GEO satellites", "ctrl_geo_umbra_R", "ctrl_geo_umbra_lo", "ctrl_geo_umbra_hi", RED, "expect < 1"),
        ("stars", "ctrl_star_umbra_R", "ctrl_star_umbra_lo", "ctrl_star_umbra_hi", BLUE, "expect = 1"),
        ("known asteroids", "ctrl_ast_umbra_R", "ctrl_ast_umbra_lo", "ctrl_ast_umbra_hi", GREEN, "expect > 1 (opposition)"),
    ]
    y = 5.9
    for i, (name, rk, lok, hik, colour, note) in enumerate(rows):
        r = num(rk)
        ax.text(3.25, y, name, color=FG, fontsize=20, ha="right", va="center")
        ax.text(3.25, y - 0.42, note, color=DIM, fontsize=14, ha="right", va="center")
        if ph * 5 > i:
            if lok:
                ax.plot([X(num(lok)), X(num(hik))], [y, y], color=colour, lw=4, zorder=3)
            ax.scatter([X(r)], [y], s=220, c=colour, zorder=4, edgecolors="white")
            ax.text(X(r), y + 0.32, f"R = {V(rk)}", color=FG, fontsize=17, ha="center")
        y -= 1.05
    ax.text(0.6, 0.95, "Labelling removes flashes equally inside and outside the shadow (expected R with no signal ≈ 1.000).", color=DIM, fontsize=18)


def s12_poss1(fig, ph):
    ax = full_ax(fig)
    title(ax, "POSS-I measured: no deficit within-plate")
    subtitle(ax, "Plate-by-plate expectation removes the weighting artefact")
    # O vs E bars under expectations
    bars = [
        ("within-plate", V("poss1_E_primary"), num("poss1_E_primary"), GREEN),
        ("equal-plate", V("poss1_E_equal"), num("poss1_E_equal"), BLUE),
        ("hemispheric", V("poss1_E_hemi"), num("poss1_E_hemi"), RED),
    ]
    ax.text(0.6, 6.15, f"Observed in umbra: {V('poss1_O')}", color=FG, fontsize=22, fontweight="bold")
    x = 0.7
    maxe = max(b[2] for b in bars)
    for bi, (name, lab, val, colour) in enumerate(bars):
        grow = min(1.0, max(0.0, ph * 4 - bi * 0.55 - 0.2))
        h = 3.4 * (val / maxe) * grow
        ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
            (x, 2.2), 3.1, max(h, 0.03), facecolor=colour, edgecolor="none", zorder=2))
        if grow > 0.95:
            oy = 2.2 + 3.4 * (num("poss1_O") / maxe)
            ax.plot([x - 0.15, x + 3.25], [oy, oy], color="white", lw=3, zorder=4)
            if bi == 0:
                ax.text(x + 1.55, oy + 0.18, f"O = {V('poss1_O')}", color="white", fontsize=17, ha="center", fontweight="bold")
        ax.text(x + 1.55, 2.2 + h - 0.38, f"E = {lab}", color="white", fontsize=19, ha="center", fontweight="bold")
        ax.text(x + 1.55, 1.8, name, color=FG, fontsize=17, ha="center", va="top")
        x += 3.5
    # R panel
    card(ax, 11.3, 2.2, 4.1, 4.1)
    ax.text(11.6, 5.95, "Within-plate R", color=GREEN, fontsize=22, fontweight="bold", va="top")
    ax.text(11.6, 5.3, f"{V('poss1_R_primary')}  [{V('poss1_R_primary_lo')}, {V('poss1_R_primary_hi')}]", color=FG, fontsize=26, va="top")
    ax.text(11.6, 4.55, f"DFS R = {V('poss1_R_dfs')}\nEqual-plate R = {V('poss1_R_equal')}\nHemispheric R = {V('poss1_R_hemi')}", color=FG, fontsize=18, va="top", linespacing=1.5)
    ax.text(0.6, 1.15, f"Plates cover the shadow unequally: average {V('poss1_mean_per_plate')} per plate, shadow-weighted {V('poss1_shadow_mean_per_plate')}.", color=FG, fontsize=19)
    ax.text(0.6, 0.7, f"Only {V('poss1_plates_touching')} touch the umbra; XE422 holds {V('poss1_xe422_share')}. Ratio at the {V('poss1_shuffled_pctile')} of the shuffled null.", color=DIM, fontsize=17)


def s13_placeholder(fig, ph):
    ax = full_ax(fig)
    title(ax, "ZTF main result")
    if pending("R_primary"):
        card(ax, 2.2, 2.6, 11.6, 3.6, face="#241a10", edge=ORANGE)
        ax.text(8.0, 5.3, "NUMBERS PENDING", color=ORANGE, fontsize=64, ha="center", fontweight="bold")
        ax.text(8.0, 4.15, "Main sample not yet opened for the confirmatory run.\nThis slide fills from video/values.json when it is.", color=FG, fontsize=22, ha="center", va="top", linespacing=1.5)
        ax.text(8.0, 2.85, "Left blank on purpose — a missing number, not zero.", color=DIM, fontsize=17, ha="center")
    else:
        card(ax, 2.2, 2.6, 11.6, 3.6, face="#14251c", edge=GREEN)
        ax.text(8.0, 5.2, f"R = {V('R_primary')}   [{V('R_primary_lo')}, {V('R_primary_hi')}]", color=FG, fontsize=44, ha="center", fontweight="bold")
        ax.text(8.0, 4.1, f"O = {V('O_primary')} · E = {V('E_primary')} · σ_sys = {V('sigma_sys')}\n{V('verdict_q2')}", color=FG, fontsize=21, ha="center", va="top", linespacing=1.5)
    # tuning inset, clearly not the result
    card(ax, 0.6, 0.55, 14.8, 1.55, face="#111830", edge="#3a466e")
    ax.text(0.95, 1.8, "For scale only — tuning-night method validation, NOT the result:", color=DIM, fontsize=18, va="top")
    ax.text(0.95, 1.3, f"R = {V('tuning_primary_R')} [{V('tuning_primary_lo')}, {V('tuning_primary_hi')}] · {V('tuning_primary_OE')} in umbra · σ_sys ≈ {V('sigma_sys_umbra')}", color=FG, fontsize=20, va="top")


def s14_limitations(fig, ph):
    ax = full_ax(fig)
    title(ax, "Honest limitations")
    cards = [
        ("Placebo scatter", f"Same-size control\nregions: mean R\n{V('placebo_mean')}, SD\n{V('placebo_sd')}.", RED),
        ("3σ floor", f"A claim needs a\ndeficit of\n{V('power_3sigma_pct')} —\nhowever much data.", ORANGE),
        ("Depth & cuts", f"Alerts turn on\n{V('alert_turnon_mag')} mag\nbrighter than depth;\nC3 loses\n{V('c3_train_loss_pct')} of\ntrain members.", BLUE),
        ("The i band", f"Unexplained tuning\ndeficit R =\n{V('iband_R')}, on a few\nnights. We do not\nunderstand it.", YELLOW),
    ]
    x = 0.6
    for head, body, colour in cards:
        card(ax, x, 2.7, 3.62, 3.6)
        ax.text(x + 0.3, 5.95, head, color=colour, fontsize=23, fontweight="bold", va="top")
        ax.text(x + 0.3, 5.35, body, color=FG, fontsize=18, va="top", linespacing=1.45)
        x += 3.82
    ax.text(0.6, 2.1, "A null would not mean there are no orbiting reflectors, nor that any plate flash is unreal.", color=FG, fontsize=21)
    ax.text(0.6, 1.5, "POSS-I glint simulation and shape comparison: planned, not done. No statement is made about them.", color=DIM, fontsize=19)
    ax.text(0.6, 0.95, "What the test sees: unexplained one-off ZTF flashes above the alert stream's depth, at one orbit radius.", color=DIM, fontsize=19)
