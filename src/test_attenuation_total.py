import numpy as np
import pandas as pd
import pytest

import attenuation_total as at


@pytest.mark.parametrize("q", [0.0, 0.3, 0.66, 1.0, 1.4])
@pytest.mark.parametrize("f", [0.0, 0.27, 0.6])
def test_transform_inverts_the_shrinkage_law(q, f):
    assert at.undo_shrinkage(q / (1 - (1 - q) * f), f) == pytest.approx(q)


def test_no_scatter_keeps_the_bootstrap_interval():
    assert at.total_interval(0.707, 0.222, 0.648, 0.373, 0.984, 0.0) == pytest.approx((0.373, 0.984))


def test_scatter_adds_in_quadrature():
    # f = 0: q is R, so the shift is 1.96 sigma_sys exactly
    lo, hi = at.total_interval(0.8, 0.0, 0.8, 0.77, 0.83, 0.04 / 1.96)
    assert (lo, hi) == pytest.approx((0.75, 0.85))


def test_scatter_lookup_needs_the_right_row():
    e = pd.DataFrame({"R": [0.8, 0.8, 0.9, 0.9], "O": [10, 20, 30, 30], "sigma_sys": [0.05, 0.07, 0.01, 0.02]})
    assert at.placebo_scatter(e, 0.8, 20) == 0.07
    with pytest.raises(ValueError):
        at.placebo_scatter(e, 0.81, 20)
    with pytest.raises(ValueError):
        at.placebo_scatter(e, 0.9, 30)


def test_published_table_matches_its_sources():
    t = pd.read_csv(at.OUT / "attenuation.csv").set_index("sample")
    assert (t["q_tot_lo"] <= t["q_lo"] + 1e-12).all() and (t["q_tot_hi"] >= t["q_hi"] - 1e-12).all()
    named = {"main all": ("main_shadow_significance", None)}
    named |= {f"main {p}": ("shape_main_followup", p) for p in ("p0.05", "p0.10", "p0.20", "p0.30", "p0.50")}
    named |= {s: ("shape_tuning_confirm", s) for s in t.index if s.startswith("tuning")}
    for sample, (source, variant) in named.items():
        s = pd.read_csv(at.OUT / f"{source}.csv")
        if variant is None:
            s = s[(s["group"] == "unexplained_now") & (s["band"] == "gr") & (s["region"] == "umbra_42164")]
        else:
            s = s[(s["variant"] == variant) & (s["family"] == "umbra_42164")]
        assert len(s) == 1, sample
        assert np.isclose(t.loc[sample, "sigma_sys"], s["sigma_sys"].iloc[0]), sample
