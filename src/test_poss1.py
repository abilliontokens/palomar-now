"""Synthetic tests for poss1 (Q4 POSS-I shadow statistic)."""

import numpy as np
import pandas as pd
import pytest

import poss1
from shadow_indep import antisolar_point


JD = 2460000.5


def _plates(frame):
    return frame


def test_plate_grid_contains_centre_and_weights_sum_to_footprint():
    ra, dec, w = poss1.plate_grid_points(10.0, 20.0, 6.5, 6.5, n=11)
    assert len(ra) == 121
    assert w.sum() == pytest.approx(6.5 * 6.5, rel=0.02)
    # Central cell is within half a cell of the centre.
    d = poss1._haversine_sep_deg(ra, dec, 10.0, 20.0)
    assert d.min() < 0.35


def test_plate_grid_disc_variant_via_fractions(monkeypatch):
    # A tiny plate centred on the anti-solar point is (nearly) wholly in umbra.
    ra_as, dec_as = antisolar_point(np.array([JD]))
    plates = pd.DataFrame(
        {
            "plate": ["P1", "P2"],
            "ra_cen": [float(ra_as[0]), float((ra_as[0] + 180.0) % 360.0)],
            "dec_cen": [float(dec_as[0]), float(-dec_as[0])],
            "size_x_deg": [0.5, 0.5],
            "size_y_deg": [0.5, 0.5],
            "jd_mid": [JD, JD],
        }
    )
    f = poss1.plate_fractions(plates, radii=(42164.0,), grid_n=7)
    assert f["f_umbra_42164"].iloc[0] > 0.85
    assert f["f_umbra_42164"].iloc[1] == 0.0


def test_dfs_is_subset_of_umbra():
    ra_as, dec_as = antisolar_point(np.array([JD]))
    # Points near the anti-solar point: DFS (2 deg inside the edge) subset.
    ra = float(ra_as[0]) + np.array([-3.0, 0.0, 3.0, 20.0])
    dec = np.full(4, float(dec_as[0]))
    m = poss1.shadow_masks(ra, dec, JD, orbit_radius_km=42164.0)
    assert set(m) == {"umbra_42164", "dfs_42164"}
    assert np.all(~m["dfs_42164"] | m["umbra_42164"])


def test_doherty_masks_antisun_and_opposite():
    ra_as, dec_as = poss1._meeus_sun_ra_dec(JD)
    ra_as = (float(ra_as) + 180.0) % 360.0
    dec_as = float(-dec_as)
    m = poss1.doherty_masks(
        np.array([ra_as, (ra_as + 180.0) % 360.0]),
        np.array([dec_as, -dec_as]),
        JD,
    )
    assert m["doherty_umbra_42164"].tolist() == [True, False]


def test_expectations_and_point_R_hand_example():
    summaries = pd.DataFrame({"N": [100, 300], "O_umbra_42164": [10, 30]})
    plate_f = pd.DataFrame({"f_umbra_42164": [0.1, 0.2]})
    plates = pd.DataFrame({"area_deg2": [42.0, 42.0]})
    e = poss1.expectations(summaries, plate_f, plates, "umbra_42164")
    assert e["O"] == 40.0
    assert e["E_primary"] == pytest.approx(100 * 0.1 + 300 * 0.2)
    assert e["E_area_catalogue"] == pytest.approx(e["E_equal_catalogue"])
    assert poss1.point_R(40, e["E_primary"]) == pytest.approx(40 / 70.0)


def test_bootstrap_R_shapes_and_seed():
    rng = np.random.default_rng(1)
    n = 400
    summaries = pd.DataFrame({"N": np.full(n, 100), "O_umbra_42164": rng.poisson(1, n)})
    plate_f = pd.DataFrame({"f_umbra_42164": np.full(n, 0.01)})
    plates = pd.DataFrame({"area_deg2": np.full(n, 42.0)})
    b = poss1.bootstrap_R(summaries, plate_f, plates, "umbra_42164", n_reps=200, seed=3)
    assert 0.9 < b["primary"]["R_median"] < 1.1
    assert b["primary"]["ci_lo"] <= b["primary"]["R_median"] <= b["primary"]["ci_hi"]


def test_permutation_Rs_identity_donor_uses_diagonal():
    # Two plates, one season. M[p,q] counts, F[p,q] fractions.
    M = np.array([[10.0, 0.0], [5.0, 20.0]])
    F = np.array([[0.1, 0.0], [0.0, 0.2]])
    Np = np.array([100.0, 100.0])
    seasons = np.array([2000, 2000])
    Rs = poss1.permutation_Rs(M, F, Np, seasons, n_perm=400, seed=0)
    # Only two possible donors: identity (R=(10+20)/30=1) or swap (R=5/10=0.5... E=100*0+100*0=0 -> nan handled as point_R nan)
    vals = Rs[~np.isnan(Rs)]
    assert set(np.round(vals, 6)).issubset({1.0})


def test_build_plate_table_fallback_flagged(monkeypatch):
    cat = pd.DataFrame(
        {
            "RA": [10.0, 20.0],
            "Dec": [0.0, 10.0],
            "Name": ["PX001", "PX002"],
            "prob": [0.5, 0.5],
            "NEW_UT": ["1953-01-09T07:07:00", "1953-01-10T07:07:00"],
        }
    )
    headers = pd.DataFrame(
        [
            {
                "REGION": "PX001",
                "PLATERA": 10.0,
                "PLATEDEC": 0.0,
                "DATE-OBS": "1953-01-09T07:07:00",
                "EXPOSURE": 60,
                "NAXIS1": 14000,
                "NAXIS2": 14000,
                "XPIXELSZ": 25.0,
                "YPIXELSZ": 25.0,
                "PLTSCALE": 67.2,
                "PLATEID": "08L9",
                "PLTLABEL": "E641",
            }
        ]
    )
    plates = poss1.build_plate_table(headers, cat)
    assert plates["time_source"].tolist() == ["header", "fallback08"]
    # header mid-exposure = start + 30 min
    assert plates["jd_mid"].iloc[0] - plates["jd_start"].iloc[0] == pytest.approx(30.0 / 1440.0)
    # fallback is 08:00 UTC on the NEW_UT date
    from astropy.time import Time

    fb = Time(plates["jd_mid"].iloc[1], format="jd", scale="utc")
    assert (fb.datetime.hour, fb.datetime.minute) == (8, 0)
    assert plates["season"].iloc[0] == 1952  # January -> Sep-1952 season


def test_newut_comparison_hundredths_cluster():
    # NEW_UT exactly the hundredths reading of DATE-OBS (start).
    plates = pd.DataFrame(
        {
            "time_source": ["header", "header"],
            "DATE-OBS": ["1953-03-09T05:25:00", "1954-11-22T07:37:00"],
            "new_ut": ["1953-03-09T05:15:00", "1954-11-23T07:22:12"],
            "exposure_min": [45.0, 45.0],
        }
    )
    out = poss1.newut_comparison(plates)
    assert out["start_hundredths"]["frac_within_2min"] == 1.0
    assert out["mid_as_written"]["frac_within_2min"] < 1.0


def test_epoch_mismatch_masks_run_and_shape():
    ra = np.array([0.0, 180.0])
    dec = np.array([0.0, 0.0])
    m = poss1.epoch_mismatch_masks(ra, dec, np.array([JD, JD]))
    assert set(poss1.REGIONS).issubset(m)
    assert all(v.shape == (2,) for v in m.values())
