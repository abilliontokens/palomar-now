"""S11 controls, S12 POSS-I result, S13 ZTF main result, S16 flash lines, S14 limitations."""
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
    title(ax, "POSS-I plates: too few to settle it")
    subtitle(ax, "Observed against three ways to build the expected count")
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
    ax.text(11.6, 6.05, "Within-plate R", color=GREEN, fontsize=20, fontweight="bold", va="top")
    ax.text(11.6, 5.55, f"{V('poss1_R_primary')}  [{V('poss1_R_primary_lo')}, {V('poss1_R_primary_hi')}]", color=FG, fontsize=22, va="top")
    if ph > 0.3:
        ax.text(11.6, 4.8, "Corrected ratio", color=ORANGE, fontsize=20, fontweight="bold", va="top")
        ax.text(11.6, 4.3, f"shadow: {V('poss1_q')}  [{V('poss1_q_lo')}, {V('poss1_q_hi')}]\ndarkest part: {V('poss1_q_dfs')}  [{V('poss1_q_dfs_lo')}, {V('poss1_q_dfs_hi')}]", color=FG, fontsize=16, va="top", linespacing=1.6)
        ax.text(11.6, 3.15, "Claimed deficit of 30%: 0.70\n1 means no shadow effect", color=DIM, fontsize=15, va="top", linespacing=1.5)
    ax.text(0.6, 1.15, f"Average {V('poss1_mean_per_plate')} flashes per plate, {V('poss1_shadow_mean_per_plate')} on those in the shadow: chance, or the shadow itself.", color=FG, fontsize=19)
    ax.text(0.6, 0.7, f"Only {V('poss1_plates_touching')} plates touch the shadow. A true deficit of 30% would still give a within-plate R of about {V('poss1_R_if_30')}.", color=DIM, fontsize=17)


def s13_main(fig, ph):
    ax = full_ax(fig)
    title(ax, "ZTF main result: no shadow deficit")
    subtitle(ax, f"{V('n_nights_main')} main-sample nights, unexplained flashes, g+r, GEO umbra")
    top = 3.6 / num("O_primary")
    for i, (x, lab, key, colour) in enumerate(((1.4, "expected", "E_primary", BLUE), (4.4, "observed", "O_primary", GREEN))):
        h = 3.6 * min(1.0, max(0.02, ph * 8)) * num(key) * top / 3.6
        ax.add_patch(Rectangle((x, 2.0), 2.4, h, facecolor=colour, zorder=2))
        ax.text(x + 1.2, 2.0 + h + 0.15, V(key), color=FG, fontsize=26, ha="center", fontweight="bold")
        ax.text(x + 1.2, 1.8, lab, color=FG, fontsize=20, ha="center", va="top")
    card(ax, 8.2, 2.0, 7.2, 4.4, face="#14251c", edge=GREEN)
    ax.text(8.6, 6.0, f"R = {V('R_primary')}", color=FG, fontsize=46, va="top", fontweight="bold")
    ax.text(8.6, 4.95, f"95% interval {V('R_primary_lo')} to {V('R_primary_hi')}\nsystematic uncertainty {V('sigma_sys')}", color=FG, fontsize=22, va="top", linespacing=1.5)
    ax.text(8.6, 3.6, V("verdict_q2"), color=GREEN, fontsize=19, va="top")
    if ph > 0.7:
        ax.text(8.6, 2.95, f"Assuming an even sky instead: R = {V('hemi_R_main')}\n(an artefact of the expectation)", color=ORANGE, fontsize=19, va="top", linespacing=1.4)
    ax.text(0.6, 0.6, f"Tuning nights, for comparison: R = {V('tuning_primary_R')} [{V('tuning_primary_lo')}, {V('tuning_primary_hi')}]", color=DIM, fontsize=17)


def s17_starlike(fig, ph):
    ax = full_ax(fig)
    title(ax, "Many of these flashes are not light")
    subtitle(ax, "Exploratory: found after the main result")
    card(ax, 0.6, 1.9, 6.0, 4.6)
    ax.text(0.95, 6.15, "Sharper than a star image", color=ORANGE, fontsize=22, fontweight="bold", va="top")
    ax.text(0.95, 5.45, f"unexplained flashes: {V('eye_sharp')}\nknown asteroids: {V('eye_sharp_ast')}", color=FG, fontsize=21, va="top", linespacing=1.6)
    ax.text(0.95, 4.2, f"False signals from the camera, cause unknown. In four\nchannels {V('fp_hot')} the average (asteroids {V('fp_hot_ast')})", color=DIM, fontsize=15, va="top", linespacing=1.4)
    if ph > 0.35:
        ax.text(0.95, 3.3, f"As wide as a star image: {V('starlike_share')}\n({V('starlike_ast')} of known asteroids pass)", color=GREEN, fontsize=19, va="top", linespacing=1.5)
    X = _forest_ax(ax, 9.6, 1.9, 5.8, 4.4)
    rows = [("too sharp", "sharp_R", "sharp_tun", DIM), ("star-like, loose", "starlike_R5", "starlike_tun5", GREEN),
            ("star-like, strict", "starlike_R50", "starlike_tun50", GREEN)]
    for i, (name, main, tun, colour) in enumerate(rows):
        y = 5.5 - 1.4 * i
        ax.text(9.45, y, name, color=FG, fontsize=18, ha="right", va="center")
        if ph > 0.45 + 0.1 * i:
            ax.scatter([X(num(main))], [y], s=240, c=colour, zorder=4, edgecolors="white")
            ax.text(X(num(main)), y + 0.3, V(main), color=FG, fontsize=17, ha="center")
        if ph > 0.72:
            ax.scatter([X(num(tun))], [y - 0.38], s=130, facecolors="none", edgecolors=colour, linewidths=2.5, zorder=4)
            ax.text(X(num(tun)) - 0.25, y - 0.38, V(tun), color=DIM, fontsize=15, ha="right", va="center")
    ax.text(9.6, 1.5, "filled: main nights     open: tuning nights     R = observed / expected", color=DIM, fontsize=15)
    if ph > 0.78:
        ax.text(0.6, 1.25, f"Star-like, strict: {V('fp_quiet_R')} in the quiet half of the camera, {V('fp_noisy_R')} in the noisy half", color=GREEN, fontsize=17, va="center")
    if ph > 0.88:
        ax.text(0.6, 0.6, "A lead, not a proof. Likely cause: glints from satellites outside our catalogues.", color=FG, fontsize=20)


def s16_lines(fig, ph):
    ax = full_ax(fig)
    title(ax, "What was left in the darkest shadow")
    subtitle(ax, f"{V('n_unexpl_dfs')} unexplained flashes, {V('line_count')} evenly spaced lines")
    im = plt.imread(VIDEO.parent / "results" / "candidates" / "lines.png")
    iax = fig.add_axes([0.035, 0.36, 0.93, 0.43])
    iax.imshow(im)
    iax.axis("off")
    if ph > 0.35:
        ax.text(0.6, 2.05, f"Lines of three or more: {V('line_rule_n')} real, {V('line_rule_null')} with scrambled positions. Most are coincidence.", color=FG, fontsize=20, va="top")
    if ph > 0.55:
        ax.text(0.6, 1.45, f"Panels 2 and 3: the same object, {V('line_gap_min')} minutes apart, moving {V('line_rate')} arcseconds per second.", color=FG, fontsize=20, va="top")
    if ph > 0.75:
        ax.text(0.6, 0.85, f"Beyond {V('line_sunlit_km')} km the same sightlines are sunlit: most likely untracked high-orbit objects.", color=GREEN, fontsize=20, va="top")


def s14_limitations(fig, ph):
    ax = full_ax(fig)
    title(ax, "Honest limitations")
    cards = [
        ("Placebo scatter", f"Same-size control\nregions: mean R\n{V('placebo_mean_main')}, SD\n{V('placebo_sd_main')}.", RED),
        ("3σ floor", f"A claim needs a\ndeficit of\n{V('floor_main')}.", ORANGE),
        ("Depth & cuts", f"Alerts turn on\n{V('alert_turnon_mag')} mag\nbrighter than depth;\nC3 loses\n{V('c3_train_loss_pct')} of\ntrain members.", BLUE),
        ("The i band", f"Alone it gives\nR = {V('iband_R_main')}. Not\nsignificant, and not\nunderstood.", YELLOW),
    ]
    x = 0.6
    for head, body, colour in cards:
        card(ax, x, 2.7, 3.62, 3.6)
        ax.text(x + 0.3, 5.95, head, color=colour, fontsize=23, fontweight="bold", va="top")
        ax.text(x + 0.3, 5.35, body, color=FG, fontsize=18, va="top", linespacing=1.45)
        x += 3.82
    ax.text(0.6, 2.1, "A null would not mean there are no orbiting reflectors, nor that any plate flash is unreal.", color=FG, fontsize=21)
    ax.text(0.6, 1.5, f"Today's glints on a 1950s plate: {V('sim_per_plate')} per plate, against {V('sim_vasco_per_plate')} catalogued flashes ({V('sim_factor')} times more).", color=DIM, fontsize=19)
    ax.text(0.6, 0.95, "What the test sees: unexplained one-off ZTF flashes above the alert stream's depth, at one orbit radius.", color=DIM, fontsize=19)
