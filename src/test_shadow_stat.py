"""Tests for coverage (image shadow fractions) and shadow_stat (R estimator).

Run:  pytest src/test_shadow_stat.py   (from the repo root, venv active)
Synthetic data only; no alert/IRSA files are read.
"""
import numpy as np
import pandas as pd
import pytest

import coverage as cov
import shadow_stat as ss
from shadow_indep import antisolar_point, shadow_state

JD_MIDNIGHT = 2460666.824305556  # 2024-12-22 07:47 UTC


def _box_image(pid, ra_c, dec_c, jd_start, half=1.5, fid=1, maglimit=20.0):
    cs = [
        (ra_c + half, dec_c + half),
        (ra_c - half, dec_c + half),
        (ra_c - half, dec_c - half),
        (ra_c + half, dec_c - half),
    ]
    row = {
        "pid": pid, "obsjd": jd_start, "exptime": 30.0, "fid": fid,
        "maglimit": maglimit, "nid": 1, "field": 1, "rcid": 1, "seeing": 2.0,
    }
    for i, (r, c) in enumerate(cs, 1):
        row[f"ra{i}"] = r % 360.0
        row[f"dec{i}"] = c
    return row


def test_image_around_antisolar_is_umbra_and_60deg_away_is_not():
    ra_a, dec_a = (float(x) for x in antisolar_point(JD_MIDNIGHT))
    imgs = pd.DataFrame(
        [
            _box_image(1, ra_a, dec_a, JD_MIDNIGHT - 15 / 86400),
            _box_image(2, ra_a + 60.0, dec_a, JD_MIDNIGHT - 15 / 86400),
        ]
    )
    out = cov.compute_coverage(imgs)
    assert out.loc[0, "frac_umbra_42164"] > 0.99
    assert out.loc[0, "frac_dfs_42164"] > 0.99
    assert out.loc[1, "frac_umbra_42164"] == 0.0
    # Placebo regions are displaced 30 deg: zero for the centred image.
    assert out.loc[0, "frac_placebo_p30_umbra_42164"] == 0.0
    assert out.loc[0, "frac_placebo_m30_umbra_42164"] == 0.0
    # 3x3 deg box at dec ~23.4 deg: area ~9*cos(dec) sq deg.
    assert out.loc[0, "area_deg2"] == pytest.approx(9 * np.cos(np.radians(dec_a)), rel=0.02)


def test_kernel_agrees_with_reference_shadow_indep():
    rng = np.random.default_rng(0)
    ra_a, dec_a = (float(x) for x in antisolar_point(JD_MIDNIGHT))
    n = 3000
    ras = ra_a + rng.normal(0, 8, n)
    decs = dec_a + rng.normal(0, 8, n)
    jds = JD_MIDNIGHT + rng.normal(0, 0.2, n)
    mine = cov.classify_sightlines(ras, decs, jds)
    for radius, name in [(42164.0, "umbra_42164"), (8371.0, "umbra_8371"), (26371.0, "umbra_26371")]:
        ref = shadow_state(ras, decs, jds, orbit_radius_km=radius)
        agree = np.mean(mine[name] == (ref.state == "umbra"))
        assert agree > 0.99, (name, agree)
    ref = shadow_state(ras, decs, jds, orbit_radius_km=42164.0)
    assert np.mean(mine["penumbra_42164"] == (ref.state == "penumbra")) > 0.99
    assert np.nanmedian(np.abs(mine["ang_geocentric_deg"] - ref.ang_geocentric_deg)) < 0.05
    # DFS is a subset of umbra, strictly smaller away from the centre.
    assert np.all(mine["dfs_42164"] <= mine["umbra_42164"])


def test_jd_to_ymd_known_dates():
    jd = np.array([2451545.0, 2458346.65, 2460666.824305556, 2459000.5])
    y, m, d = cov.jd_to_ymd(jd)
    got = list(zip(y.tolist(), m.tolist(), d.tolist()))
    assert got[0] == (2000, 1, 1)
    assert got[1][:2] == (2018, 8)
    assert got[2] == (2024, 12, 22)
    assert got[3] == (2020, 5, 31)


def _synthetic_stats(rng, n_nights=25, images_per_night=160, rate=20.0):
    """Sufficient statistics for uniformly distributed synthetic flashes.

    Images have fixed strata (3 fids x 2 magbins x 2 gal bands x 1 year
    present) and a random in-region fraction; flashes per image are
    Poisson(rate * area) with in-region counts Binomial(N, frac).
    """
    n_images = n_nights * images_per_night
    night_idx = np.repeat(np.arange(n_nights), images_per_night)
    stratum_idx = rng.integers(0, 12, n_images)
    area = rng.uniform(8.0, 9.5, n_images)
    frac = rng.beta(0.7, 3.0, n_images)  # mean ~0.19 of area in region

    def agg(weights):
        s = rng.multinomial(1, [1.0])  # placeholder to keep rng flow simple
        return np.bincount(night_idx * 12 + stratum_idx, weights=weights, minlength=n_nights * 12).reshape(n_nights, 12)

    A = agg(area)
    AR = agg(area * frac)
    n_flash = rng.poisson(rate * area / 9.0)
    o_flash = rng.binomial(n_flash, frac)
    N = agg(n_flash.astype(float))
    O = agg(o_flash.astype(float))
    return {"nights": np.arange(n_nights), "stratum_keys": list(range(12)), "A": A, "AR": AR, "N": N, "O": O}


def test_R_unbiased_on_synthetic_uniform_data():
    rng = np.random.default_rng(42)
    rs = []
    for _ in range(200):
        stats = _synthetic_stats(rng)
        r, o, e = ss.point_R(stats)
        assert e > 0 and o > 0
        rs.append(r)
    assert abs(np.mean(rs) - 1.0) < 0.01


def test_bootstrap_ci_coverage_about_95pct():
    rng = np.random.default_rng(7)
    covered = 0
    n_sims = 100
    for _ in range(n_sims):
        stats = _synthetic_stats(rng, n_nights=25, images_per_night=120, rate=15.0)
        res = ss.bootstrap_from_stats(stats, n_reps=1000, seed=int(rng.integers(1 << 30)))
        covered += bool(res["ci_lo"] <= 1.0 <= res["ci_hi"])
    frac = covered / n_sims
    assert 0.86 <= frac <= 1.0, frac


def _integration_frames(seed=3):
    """Real compute_coverage images + flashes with known positions."""
    rng = np.random.default_rng(seed)
    ra_a, dec_a = (float(x) for x in antisolar_point(JD_MIDNIGHT))
    rows = []
    pid = 0
    for night_off in range(4):
        jd0 = JD_MIDNIGHT - 2 / 86400 + night_off * 0.01
        for k in range(30):
            pid += 1
            rows.append(
                _box_image(
                    pid,
                    ra_a + rng.normal(0, 25),
                    dec_a + rng.normal(0, 20),
                    jd0 + rng.uniform(0, 0.05),
                    fid=int(rng.integers(1, 4)),
                    maglimit=float(rng.uniform(19, 21.5)),
                )
            )
    images = pd.DataFrame(rows)
    cov_df = cov.compute_coverage(images)
    flashes = []
    fid_counter = 0
    for _, img in images.iterrows():
        for _ in range(rng.poisson(3)):
            fid_counter += 1
            u, v = rng.uniform(0, 1, 2)
            ra = img["ra3"] + u * (img["ra4"] - img["ra3"])
            dec = img["dec3"] + v * (img["dec1"] - img["dec3"])
            flashes.append(
                {"pid": img["pid"], "ra": ra, "dec": dec, "jd": img["obsjd"], "exptime": 30.0}
            )
    # One flash whose pid has no image: must be dropped and counted.
    flashes.append({"pid": 999999, "ra": ra_a, "dec": dec_a, "jd": JD_MIDNIGHT, "exptime": 30.0})
    return cov_df, pd.DataFrame(flashes)


def test_ratio_estimate_variants_run_and_drop_unknown_pid():
    cov_df, flashes = _integration_frames()
    res = ss.ratio_estimate(cov_df, flashes, region="umbra_42164", n_boot=500, seed=1)
    assert np.isfinite(res["R"]) and res["E"] > 0
    assert res["ci_lo"] <= res["R"] <= res["ci_hi"]
    assert res["n_flashes_dropped_no_image"] == 1
    assert 0.0 <= res["p_two_sided"] <= 1.0

    res_area = ss.ratio_estimate(cov_df, flashes, region="umbra_42164", stratify=False, n_boot=200, seed=1)
    assert np.isfinite(res_area["R"])
    res_depth = ss.ratio_estimate(cov_df, flashes, region="umbra_42164", depth_weighted=True, n_boot=200, seed=1)
    assert np.isfinite(res_depth["R"])

    res_hemi = ss.hemispheric_ratio(cov_df, flashes, region="umbra_42164", n_boot=200, seed=1, n_samples=128)
    assert np.isfinite(res_hemi["R"]) and res_hemi["E"] > 0


def test_dfs_fraction_never_exceeds_umbra_fraction():
    rng = np.random.default_rng(11)
    ra_a, dec_a = (float(x) for x in antisolar_point(JD_MIDNIGHT))
    rows = [
        _box_image(i + 1, ra_a + rng.normal(0, 15), dec_a + rng.normal(0, 12), JD_MIDNIGHT - 15 / 86400)
        for i in range(50)
    ]
    out = cov.compute_coverage(pd.DataFrame(rows))
    assert np.all(out["frac_dfs_42164"] <= out["frac_umbra_42164"] + 1e-12)
    assert np.all(out["frac_umbra_8371"] >= out["frac_umbra_42164"] - 1e-12)


def test_within_night_ratio_matches_night_stratified_stats_and_ignores_night_rates():
    cov_df, flashes = _integration_frames()
    cols = ss.STRATUM_COLS + ("night",)
    prepared = ss.attach_flash_strata(flashes, cov_df, "umbra_42164")
    got = ss.within_night_ratio(cov_df, prepared, "umbra_42164", n_reps=200)
    ref = ss.point_R(ss.build_sufficient_stats(cov_df, prepared, "umbra_42164", stratum_cols=cols))
    assert np.allclose([got["R"], got["O"], got["E"]], ref)
    # Multiplying one night's flash rate must leave that night's O/E unchanged.
    night = prepared["night"].iloc[0]
    one = prepared[prepared["night"] == night]
    imgs = cov_df[cov_df["night"] == night]
    single = ss.within_night_ratio(imgs, one, "umbra_42164", n_reps=50)
    boosted = ss.within_night_ratio(imgs, pd.concat([one] * 5), "umbra_42164", n_reps=50)
    assert boosted["R"] == pytest.approx(single["R"])


def test_calibrated_significance_adds_only_excess_placebo_scatter():
    rng = np.random.default_rng(5)
    boot_sd, R = 0.07, 0.78
    var = np.full(12, boot_sd**2)
    # Placebo scatter no larger than the bootstrap explains: no systematic term,
    # so z is the plain (R - 1) / boot_sd.
    quiet = 1.0 + 0.5 * boot_sd * rng.standard_normal(12)
    res = ss.calibrated_significance(R, boot_sd**2, quiet, var)
    assert res["sigma_sys"] == 0.0
    assert res["z_calibrated"] == pytest.approx((R - 1.0) / boot_sd)
    # Injected placebo systematic is recovered and weakens the significance.
    true_sys = 0.2
    many = 1.0 + rng.normal(0.0, np.hypot(boot_sd, true_sys), 4000)
    loud = ss.calibrated_significance(R, boot_sd**2, many, np.full(4000, boot_sd**2))
    assert loud["sigma_sys"] == pytest.approx(true_sys, rel=0.05)
    assert loud["z_calibrated"] == pytest.approx((R - 1.0) / np.hypot(boot_sd, loud["sigma_sys"]))
    assert loud["p_calibrated"] > 0.2 > 0.01 > res["p_calibrated"]
    # Empty placebo regions (no expected flashes) are ignored, not propagated as NaN.
    gap = ss.calibrated_significance(R, boot_sd**2, np.r_[quiet, np.nan], np.r_[var, np.nan])
    assert gap["n_placebos"] == 12 and gap["p_calibrated"] == res["p_calibrated"]


def test_centred_significance_measures_shadow_against_placebo_level():
    # Placebos sit at 1.10 (estimator bias shared by all regions); the shadow region at 1.10
    # is not a deficit against the placebos, although it differs from 1.
    rng = np.random.default_rng(6)
    boot_sd = 0.02
    plac = 1.10 + boot_sd * rng.standard_normal(12)
    var = np.full(12, boot_sd**2)
    same = ss.calibrated_significance(1.10, boot_sd**2, plac, var)
    assert abs(same["z_centred"]) < 1.0 < abs(same["z_calibrated"])
    assert same["placebo_mean"] == pytest.approx(plac.mean())
    low = ss.calibrated_significance(0.90, boot_sd**2, plac, var)
    expected_sd = np.sqrt(boot_sd**2 + low["sigma_sys"] ** 2 + np.var(plac, ddof=1) / 12)
    assert low["z_centred"] == pytest.approx((0.90 - plac.mean()) / expected_sd)
    assert low["p_centred"] < 1e-6
