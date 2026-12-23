"""Tests of the photometric and geometric conversions behind the Q4 glint simulation."""

import math

import numpy as np
import pandas as pd
import pytest

import glint_sim as g


# --- fluence <-> magnitude ---------------------------------------------------

def test_equal_fluence_zted_to_poss_exposure_is_five_magnitudes():
    # 100x longer exposure: the same fluence is a source 5.000 mag fainter-equivalent.
    assert g.equal_fluence_mag(15.0, 30.0, 3000.0) == pytest.approx(20.0, abs=1e-12)


def test_equal_fluence_round_trip_and_arrays():
    m = np.array([12.0, 17.3, 20.1])
    out = g.equal_fluence_mag(g.equal_fluence_mag(m, 30.0, 2400.0), 2400.0, 30.0)
    np.testing.assert_allclose(out, m, atol=1e-12)


def test_equal_fluence_conserves_photon_count():
    # A constant source of m_z for 30 s and one of m_p for T_p deposit the same photons.
    m_z, t_z, t_p = 16.0, 30.0, 2700.0
    m_p = g.equal_fluence_mag(m_z, t_z, t_p)
    assert 10 ** (-0.4 * m_z) * t_z == pytest.approx(10 ** (-0.4 * m_p) * t_p, rel=1e-12)


def test_glint_peak_mag_one_millisecond_flash_in_30s():
    # A 1 ms flash that adds up to magnitude 15 over 30 s peaks 11.19 mag brighter.
    assert g.glint_peak_mag(15.0, 30.0, 1e-3) == pytest.approx(15.0 - 2.5 * math.log10(3e4), abs=1e-12)
    # A flash lasting the whole exposure has no boost.
    assert g.glint_peak_mag(15.0, 30.0, 30.0) == pytest.approx(15.0)


def test_peak_mag_and_fluence_are_consistent_across_exposures():
    # Peak magnitude is a property of the flash: recovering it from ZTF or from the plate agrees.
    m_z, t_z, t_p, t = 15.5, 30.0, 3000.0, 2e-3
    m_p = g.equal_fluence_mag(m_z, t_z, t_p)
    assert g.glint_peak_mag(m_z, t_z, t) == pytest.approx(g.glint_peak_mag(m_p, t_p, t), abs=1e-12)


def test_to_plate_band_solar_colours():
    fid = np.array([1, 2, 3])
    out = g.to_plate_band(np.array([18.0, 18.0, 18.0]), fid)
    np.testing.assert_allclose(out, [18.0 - 0.44, 18.0, 18.0 + 0.11], atol=1e-12)
    assert g.to_plate_band(18.0, 2, plate_offset=0.3) == pytest.approx(18.3)


def test_plate_equivalent_mag_uses_each_images_own_exposure():
    # r-band flash of magnitude 15 in a 30 s image -> 20.0 on a 50 min plate;
    # the same magnitude in a 45 s image carries more fluence -> brighter on the plate.
    m30 = g.plate_equivalent_mag(15.0, 2, 30.0, 3000.0)
    m45 = g.plate_equivalent_mag(15.0, 2, 45.0, 3000.0)
    assert m30 == pytest.approx(20.0)
    assert m45 == pytest.approx(20.0 - 2.5 * math.log10(1.5))
    # g band: colour shift first (g -> r is 0.44 brighter), then the exposure shift.
    assert g.plate_equivalent_mag(15.44, 1, 30.0, 3000.0) == pytest.approx(20.0)


# --- trails and shapes -----------------------------------------------------------

def test_trail_length_is_rate_times_duration():
    assert g.trail_length_arcsec(15.04, 0.2) == pytest.approx(3.008)
    assert g.trail_length_arcsec(1000.0, 1e-3) == pytest.approx(1.0)


def test_elongation_of_untrailed_image_is_base():
    assert g.moment_elongation(0.0, 3.0) == pytest.approx(1.0)
    assert g.moment_elongation(0.0, 3.0, base_elongation=1.2) == pytest.approx(1.2)


def test_moment_elongation_matches_direct_second_moments():
    # Numerical second moments of a Gaussian convolved with a uniform line.
    fwhm, length = 3.0, 4.0
    sigma = fwhm / (2 * math.sqrt(2 * math.log(2)))
    rng = np.random.default_rng(1)
    n = 2_000_000
    x = rng.normal(0, sigma, n) + rng.uniform(-length / 2, length / 2, n)
    y = rng.normal(0, sigma, n)
    assert g.moment_elongation(length, fwhm) == pytest.approx(x.std() / y.std(), rel=5e-3)


def test_elongation_of_point_like_limit_is_1_64_fwhm():
    # Elongation 1.5 is reached at L = 1.645 FWHM for a round Gaussian PSF.
    assert g.trail_for_elongation(1.5, 1.0) == pytest.approx(1.6447, abs=2e-4)


def test_trail_for_elongation_inverts_moment_elongation():
    for base in (1.0, 1.15):
        for ln in (0.5, 2.0, 7.0):
            e = g.moment_elongation(ln, 2.2, base)
            assert g.trail_for_elongation(e, 2.2, base) == pytest.approx(ln, rel=1e-9)
    # Base elongation already above the limit: no trail passes.
    assert g.trail_for_elongation(1.5, 2.0, base_elongation=1.6) == 0.0


# --- sky-limited detection of trails ---------------------------------------------

def test_detection_penalty_matches_matched_filter_noise():
    fwhm, k = 3.0, 2.0
    assert g.detection_penalty_mag(0.0, fwhm) == 0.0
    # Aperture length k FWHM + L: noise grows as sqrt(area), flux needed by the same factor.
    length = 4.5
    flux_factor = math.sqrt((k * fwhm + length) / (k * fwhm))
    assert g.detection_penalty_mag(length, fwhm, k) == pytest.approx(2.5 * math.log10(flux_factor))
    assert g.detection_penalty_mag(2 * length, fwhm, k) > g.detection_penalty_mag(length, fwhm, k)


def test_detection_length_limit_inverts_penalty():
    fwhm, lim = 3.0, 20.0
    m = np.array([18.0, 19.5, 20.0, 20.4])
    ln = g.detection_length_limit(m, lim, fwhm)
    assert ln[0] > ln[1] > ln[2] == pytest.approx(0.0, abs=1e-9)
    assert ln[3] == -1.0  # fainter than the limit even as a point source
    for mm, ll in zip(m[:3], ln[:3]):
        assert mm + g.detection_penalty_mag(ll, fwhm) == pytest.approx(lim, abs=1e-9)


def test_source_to_sky_ratio():
    sky_ap = g.sky_aperture_mag(21.0, 3.0)
    assert sky_ap == pytest.approx(21.0 - 2.5 * math.log10(3.0 * 6.0))
    assert g.source_to_sky_ratio(sky_ap, 21.0, 3.0) == pytest.approx(1.0)
    assert g.source_to_sky_ratio(sky_ap + 2.5, 21.0, 3.0) == pytest.approx(0.1)
    # A longer aperture collects more sky: the same source is a smaller fraction of it.
    assert g.source_to_sky_ratio(20.0, 21.0, 3.0, length_arcsec=9.0) < g.source_to_sky_ratio(20.0, 21.0, 3.0)
    # A 20th-magnitude point source is a minor fraction of the sky in its aperture.
    assert g.source_to_sky_ratio(20.0, 21.0, 3.0) < 1.0


# --- counting ---------------------------------------------------------------------

def test_plate_events_per_flash_scales_with_area_and_time():
    # ZTF denominator = exactly one plate-sized, plate-long exposure: one flash = one event.
    assert g.plate_events_per_flash(40.0, 3000.0, 40.0 * 3000.0) == pytest.approx(1.0)
    # 100 image-exposures of 0.745 deg^2 x 30 s: a flash stands for ~58 x 100 / 100 events.
    denom = 100 * 0.745 * 30.0
    assert g.plate_events_per_flash(43.5, 3000.0, denom) == pytest.approx(43.5 * 3000.0 / denom)
    assert g.plate_events_per_flash(43.5, 3000.0, denom) == pytest.approx(58.4 * 100 / 100, rel=2e-3)


def test_exponential_slope_recovers_known_count_slope():
    rng = np.random.default_rng(3)
    alpha, lo, hi = 0.55, 22.0, 25.0
    beta = alpha * math.log(10)
    u = rng.random(200_000)
    m = lo + np.log1p(u * np.expm1(beta * (hi - lo))) / beta     # inverse CDF of exp(beta m) on [lo, hi]
    assert g.fit_exponential_slope(m, lo, hi) / math.log(10) == pytest.approx(alpha, abs=0.01)
    # Flat distribution -> zero slope; points outside the window are ignored.
    flat = rng.uniform(lo, hi, 100_000)
    assert abs(g.fit_exponential_slope(np.r_[flat, 10.0, 40.0], lo, hi)) < 0.02
    assert math.isnan(g.fit_exponential_slope([22.5, 23.0], lo, hi))


def test_angular_rate_from_unit_vectors():
    a = np.array([1.0, 0.0, 0.0])
    b = np.array([math.cos(math.radians(1.0)), math.sin(math.radians(1.0)), 0.0])
    assert g.angular_rate_arcsec_s(a, b, 10.0) == pytest.approx(360.0, rel=1e-9)  # 1 deg / 10 s


def test_altitude_classes_match_the_labeller():
    assert [g.altitude_class(x) for x in (500.0, 1999.0, 2000.0, 20200.0, 34999.0, 35786.0, np.nan)] == \
        ["LEO", "LEO", "MEO", "MEO", "MEO", "GEO", "none"]


# --- duration priors and the C5 correction ------------------------------------------------

def test_pass_fraction_log_and_uniform_match_monte_carlo():
    rng = np.random.default_rng(4)
    omega, lmax = 1000.0, 3.0
    for spec in ((1e-4, 1e-2, "log"), (1e-3, 5e-3, "uniform")):
        t = g.draw_durations(spec, 400_000, rng)
        mc = float((omega * t <= lmax).mean())
        assert g.pass_fraction_for_length(omega, lmax, spec) == pytest.approx(mc, abs=3e-3)
    # A fixed duration passes or fails outright.
    assert g.pass_fraction_for_length(1000.0, 3.0, (1e-3, 1e-3, "log")) == 1.0
    assert g.pass_fraction_for_length(5000.0, 3.0, (1e-3, 1e-3, "log")) == 0.0


def test_length_sample_undoes_c5_selection_bias():
    # Two omega populations; the fast one is mostly removed by C5 when t is broad, so the
    # surviving sample under-represents it and the weights must put it back.
    rng = np.random.default_rng(5)
    spec = (1e-4, 1e-2, "log")
    rows = pd.DataFrame({"omega_arcsec_s": [1000.0] * 50 + [6000.0] * 50, "seeing": 2.0})
    lc5 = float(g.trail_for_elongation(1.5, 2.0, 1.0))
    p_slow = float(g.pass_fraction_for_length(1000.0, lc5, spec))
    p_fast = float(g.pass_fraction_for_length(6000.0, lc5, spec))
    assert p_fast < p_slow < 1.0
    corrected = g.length_sample(rows, spec, 1.0, rng, n=300_000)
    plain = g.length_sample(rows, spec, 1.0, rng, n=300_000, c5_correction=False)
    # Only the fast population (6000"/s) can make a trail longer than 10": P(t > 10/6000 s) = 0.389.
    p_long_given_fast = (math.log10(1e-2) - math.log10(10.0 / 6000.0)) / 2.0
    frac_fast = (1 / p_fast) / (1 / p_fast + 1 / p_slow)
    assert frac_fast > 0.5
    assert (corrected > 10.0).mean() == pytest.approx(frac_fast * p_long_given_fast, abs=5e-3)
    assert (plain > 10.0).mean() == pytest.approx(0.5 * p_long_given_fast, abs=5e-3)
    assert (np.diff(corrected) >= 0).all()


def test_ecdf_handles_negative_thresholds():
    s = np.array([1.0, 2.0, 3.0, 4.0])
    np.testing.assert_allclose(g.ecdf(s, np.array([-1.0, 0.5, 2.0, 10.0])), [0.0, 0.0, 0.5, 1.0])


# --- end to end on a synthetic population --------------------------------------------

def _synthetic(n=20, m_ztf=15.0, seeing=2.0, fid=2):
    return pd.DataFrame({"magpsf": m_ztf, "fid": fid, "exptime": 30.0, "seeing": seeing,
                         "satellite_match": True, "sat_class": "LEO", "is_train": False,
                         "night": "20190101", "year": 2019}, index=range(n))


def _omega(value=0.0, n=30):
    return pd.DataFrame({"omega_arcsec_s": value, "seeing": 2.0, "sat_class": "LEO"}, index=range(n))


def test_point_flashes_at_the_limit_scale_to_plate_counts():
    # 20 flashes of ZTF magnitude 15 (plate 20.0, at the limit), no motion -> every one is
    # detected as a point.  One 30 s image of 0.745 deg2 -> plate events = 20 x A_p T_p / (A T).
    fl = _synthetic()
    scen = g.Scenario(plate=g.PlateModel(limit_mag=20.0 + 1e-6))
    ff = g.flash_frame(fl, scen, _omega(0.0), 1.0, np.random.default_rng(0), completeness=1.0)
    assert (ff["p_det"] == 1.0).all() and (ff["p_pt"] == 1.0).all()
    nights = pd.DataFrame({"night": ["20190101"], "year": [2019], "area_time": [0.745 * 30.0],
                           "n_images": [1], "area_deg2": [0.745]})
    n = g.events_per_plate(ff, nights, scen.plate, "p_det")
    assert n == pytest.approx(20 * 43.5 * 3000.0 / (0.745 * 30.0), rel=1e-9)


def test_flash_fainter_than_limit_is_never_detected_and_brighter_always_is():
    scen = g.Scenario()
    faint = g.flash_frame(_synthetic(m_ztf=15.5), scen, _omega(0.0), 1.0,
                          np.random.default_rng(0), completeness=1.0)
    bright = g.flash_frame(_synthetic(m_ztf=13.0), scen, _omega(0.0), 1.0,
                           np.random.default_rng(0), completeness=1.0)
    assert (faint["p_det"] == 0.0).all()
    assert (bright["p_det"] == 1.0).all()


def test_trailing_costs_brightness_and_splits_point_from_trail():
    # Fixed omega * t = 6 arcsec > point limit (4.9") on a 3" plate: detected only if the
    # flash is bright enough to pay the penalty, and then counted as a trail, not a point.
    spec = {**g.DEFAULT_DURATIONS, "LEO": (1e-3, 1e-3, "log")}
    scen = g.Scenario(durations=spec)
    om = _omega(6000.0)                                     # L = 6 arcsec
    pen = float(g.detection_penalty_mag(6.0, 3.0))
    just_ok = g.flash_frame(_synthetic(m_ztf=15.0 - pen - 0.01), scen, om, 1.0,
                            np.random.default_rng(0), completeness=1.0)
    just_not = g.flash_frame(_synthetic(m_ztf=15.0 - pen + 0.01), scen, om, 1.0,
                             np.random.default_rng(0), completeness=1.0)
    assert (just_ok["p_det"] == 1.0).all() and (just_ok["p_pt"] == 0.0).all()
    assert (just_not["p_det"] == 0.0).all()


def test_c5_correction_upweights_flashes_that_should_often_be_trailed_out():
    # In the sample every flash passed C5, but with a 6" trail prior C5 (limit ~3.3" at 2" seeing)
    # would have removed most parent events: each surviving flash stands for 1/p_pass events.
    spec = {**g.DEFAULT_DURATIONS, "LEO": (1e-4, 1e-2, "log")}
    scen = g.Scenario(durations=spec)
    ff = g.flash_frame(_synthetic(), scen, _omega(1000.0), 1.0, np.random.default_rng(0),
                       completeness=1.0)
    lc5 = float(g.trail_for_elongation(1.5, 2.0, 1.0))
    expect = float(g.pass_fraction_for_length(1000.0, lc5, spec["LEO"]))
    assert ff["p_pass"].iloc[0] == pytest.approx(expect, abs=4e-3)
    assert ff["c"].iloc[0] == pytest.approx(1.0 / max(expect, g.P_PASS_FLOOR), rel=3e-2)
    off = g.flash_frame(_synthetic(), g.Scenario(durations=spec, c5_correction=False), _omega(1000.0),
                        1.0, np.random.default_rng(0), completeness=1.0)
    assert off["c"].iloc[0] == pytest.approx(1.0)


def test_classes_split_matched_altitudes_and_unmatched_trains():
    fl = pd.DataFrame({"satellite_match": [True, True, False, True],
                       "sat_class": ["LEO", "GEO", "none", "none"], "is_train": [False, True, True, True]})
    assert list(g.glint_classes(fl)) == ["LEO", "GEO", "TRAIN_UNMATCHED", "TRAIN_UNMATCHED"]


def test_completeness_from_pool_ignores_flashes_c5_would_remove_anyway():
    pool = pd.DataFrame({"fwhm_ratio": [1.0, 1.0, 1.0, 2.5, 0.2],
                         "elong": [1.1, 1.2, 1.1, 1.1, 1.1],
                         "survives": [True, True, False, False, False]})
    # 3 members pass the C5 window; 2 of them survive the other cuts.
    assert g.completeness_from_pool(pool) == pytest.approx(2 / 3)


def test_wilson_interval_contains_estimate_and_is_inside_unit_interval():
    lo, hi = g.wilson_interval(30, 100)
    assert 0 <= lo < 0.3 < hi <= 1
    assert math.isnan(g.wilson_interval(0, 0)[0])


def test_psf_ratio_of_trail_is_one_for_points_and_grows_with_length():
    assert g.psf_ratio_of_trail(0.0, 3.0) == pytest.approx(1.0)
    assert g.psf_ratio_of_trail(6.0, 3.0) == pytest.approx(5 ** 0.25)
