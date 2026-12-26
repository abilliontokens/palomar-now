import numpy as np
import pandas as pd
import pytest

import poss1_attenuation as pa

F = np.array([0.0, 0.05, 0.3, 0.7, 1.0])
N = np.array([400.0, 300.0, 150.0, 90.0, 120.0])


@pytest.mark.parametrize("q", [0.3, 0.7, 1.0, 1.6])
def test_exact_counts_give_back_q(q):
    assert pa.solve_q(N * pa.inside_probability(q, F), N, F)[0] == pytest.approx(q)


def test_plates_outside_or_wholly_inside_carry_no_information():
    O = N * pa.inside_probability(0.7, F)
    assert pa.solve_q(O[1:4], N[1:4], F[1:4])[0] == pytest.approx(pa.solve_q(O, N, F)[0])
    assert np.isnan(pa.solve_q([0, 120], [400, 120], [0.0, 1.0])[0])


def test_limits():
    assert pa.solve_q([0, 0], [50, 60], [0.2, 0.5])[0] == 0
    assert np.isinf(pa.solve_q([50, 60], [50, 60], [0.2, 0.5])[0])


def test_weights_repeat_plates():
    O = np.array([0, 20, 40, 60, 120.0])
    w = np.array([1, 2, 0, 1, 1])
    i = np.repeat(np.arange(5), w)
    assert pa.solve_q(O, N, F, w)[0] == pytest.approx(pa.solve_q(O[i], N[i], F[i])[0])


def test_simulated_catalogues_are_unbiased():
    rng = np.random.default_rng(3)
    got = [pa.solve_q(rng.binomial(N.astype(int), pa.inside_probability(0.7, F)), N, F)[0] for _ in range(1500)]
    assert np.median(got) == pytest.approx(0.7, abs=0.02)


def test_published_counts_match_the_primary_table():
    t = pd.read_csv(pa.ROOT / "results/q4_poss1_attenuation.csv").set_index("region")
    primary = pd.read_csv(pa.ROOT / "results/q4_poss1_primary.csv").set_index("region")
    for region in pa.REGIONS:
        assert t.loc[region, "O"] == primary.loc[region, "O"]
        assert t.loc[region, "E"] == pytest.approx(primary.loc[region, "E_primary"])
        assert t.loc[region, "R"] == pytest.approx(primary.loc[region, "R_primary"])
