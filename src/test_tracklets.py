"""Tests for tracklets, the port of Fink's extract_tracklet_number.

Synthetic: great-circle trains with Gaussian cross-track noise among random
points, generated in a tangent-plane basis around a field centre.
"""

import numpy as np
import pandas as pd
import pytest

from tracklets import apply_tracklet_cuts, find_tracklets, label_exposures

ARCSEC = 1.0 / 206265.0
RA0, DEC0 = 180.0, 30.0


def _basis(ra_deg=RA0, dec_deg=DEC0):
    ra, dec = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    c = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    e_ra = np.array([-np.sin(ra), np.cos(ra), 0.0])
    e_dec = np.array(
        [-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]
    )
    return c, e_ra, e_dec


def _to_radec(xyz):
    xyz = np.asarray(xyz, dtype=float)
    xyz = xyz / np.linalg.norm(xyz, axis=-1, keepdims=True)
    dec = np.rad2deg(np.arcsin(xyz[..., 2]))
    ra = np.rad2deg(np.arctan2(xyz[..., 1], xyz[..., 0])) % 360.0
    return ra, dec


def _train_offsets(along_arcsec, cross_arcsec, pa_deg):
    """Points on the great circle through the centre at position angle pa."""
    c, e_ra, e_dec = _basis()
    pa = np.deg2rad(pa_deg)
    u = np.cos(pa) * e_ra + np.sin(pa) * e_dec  # along-track tangent
    v = -np.sin(pa) * e_ra + np.cos(pa) * e_dec  # cross-track tangent
    s = np.asarray(along_arcsec, dtype=float) * ARCSEC
    e = np.asarray(cross_arcsec, dtype=float) * ARCSEC
    base = np.cos(s)[:, None] * c + np.sin(s)[:, None] * u
    pts = np.cos(e)[:, None] * base + np.sin(e)[:, None] * v
    return _to_radec(pts)


def _random_points(rng, n, half_box_arcsec=12000.0):
    c, e_ra, e_dec = _basis()
    xy = rng.uniform(-half_box_arcsec, half_box_arcsec, size=(n, 2)) * ARCSEC
    pts = c + xy[:, 0:1] * e_ra + xy[:, 1:2] * e_dec
    return _to_radec(pts)


def _six_point_train(seed=1, pa_deg=25.0, sigma_arcsec=0.5):
    rng = np.random.default_rng(seed)
    along = np.arange(-150.0, 151.0, 60.0)  # 6 points, 60" apart
    cross = rng.normal(0.0, sigma_arcsec, size=len(along))
    return _train_offsets(along, cross, pa_deg)


def test_six_point_train_found_exactly():
    rng = np.random.default_rng(7)
    ra_t, dec_t = _six_point_train()
    ra_r, dec_r = _random_points(rng, 200)
    ra = np.concatenate([ra_t, ra_r])
    dec = np.concatenate([dec_t, dec_r])
    perm = np.random.default_rng(3).permutation(len(ra))
    labs = find_tracklets(ra[perm], dec[perm])
    members = np.flatnonzero(labs >= 0)
    assert len(members) == 6
    assert len(np.unique(labs[members])) == 1
    expected_positions = np.flatnonzero(perm < 6)
    assert sorted(members.tolist()) == sorted(expected_positions.tolist())


def test_random_points_alone_give_no_tracklet():
    rng = np.random.default_rng(11)
    ra, dec = _random_points(rng, 200)
    labs = find_tracklets(ra, dec)
    assert np.all(labs == -1)


def test_two_crossing_trains_separated():
    rng = np.random.default_rng(7)
    along = np.array([-180.0, -120.0, -60.0, 60.0, 120.0, 180.0])  # gap at crossing
    ra_a, dec_a = _train_offsets(along, rng.normal(0, 0.4, 6), pa_deg=20.0)
    ra_b, dec_b = _train_offsets(along, rng.normal(0, 0.4, 6), pa_deg=80.0)
    ra_r, dec_r = _random_points(rng, 150)
    ra = np.concatenate([ra_a, ra_b, ra_r])
    dec = np.concatenate([dec_a, dec_b, dec_r])
    labs = find_tracklets(ra, dec)
    assert sorted(np.flatnonzero(labs >= 0).tolist()) == list(range(12))
    assert len(np.unique(labs[:6])) == 1
    assert len(np.unique(labs[6:12])) == 1
    assert labs[0] != labs[6]


def test_min_points_three_percent_two_rule():
    rng = np.random.default_rng(9)
    along = np.array([-120.0, 0.0, 120.0])
    ra_t, dec_t = _train_offsets(along, rng.normal(0, 0.3, 3), pa_deg=40.0)
    ra_r, dec_r = _random_points(rng, 20)
    ra = np.concatenate([ra_t, ra_r])
    dec = np.concatenate([dec_t, dec_r])
    assert np.all(find_tracklets(ra, dec) == -1)  # default min_points=5
    labs = find_tracklets(ra, dec, min_points=3)
    assert sorted(np.flatnonzero(labs >= 0).tolist()) == [0, 1, 2]
    assert len(np.unique(labs[:3])) == 1


def test_too_few_points_and_bad_input():
    ra, dec = _random_points(np.random.default_rng(0), 4)
    assert np.all(find_tracklets(ra, dec) == -1)
    assert find_tracklets([], []).shape == (0,)
    with pytest.raises(ValueError):
        find_tracklets([1.0, 2.0], [1.0])
    with pytest.raises(ValueError):
        find_tracklets([1.0] * 5, [1.0] * 5, min_points=2)


def _alert_frame(rows):
    base = dict(
        ndethist=1, isdiffpos="t", ssnamenr=None, rb=0.9,
        distnr=10.0, magnr=20.0, magpsf=18.0,
    )
    return pd.DataFrame([{**base, **r} for r in rows])

def test_apply_tracklet_cuts():
    df = _alert_frame(
        [
            {},  # good
            {"distnr": 1.0, "magnr": 15.0},  # in locus: dm=-3 <1, < -4*(0+0.2)
            {"ndethist": 2},
            {"isdiffpos": "f"},
            {"ssnamenr": "2023 AB1"},
            {"ssnamenr": "null"},  # Fink's string form of null: kept
        ]
    )
    assert apply_tracklet_cuts(df).tolist() == [True, False, False, False, False, True]


def _exposure_rows(jd, ra, dec, x0=100.0, **kw):
    return [
        {
            "jd": jd, "ra": float(r), "dec": float(d),
            "xpos": x0 + 10.0 * i, "ypos": x0 + 10.0 * i, "candid": kw.pop("candid0", 0) + i,
            **kw,
        }
        for i, (r, d) in enumerate(zip(ra, dec))
    ]


def test_label_exposures_ids_dedup_and_cuts():
    jd1 = 2451545.25  # 2000-01-01 18:00:00 UTC
    jd2 = 2451545.75  # 2000-01-02 06:00:00 UTC
    ra_t, dec_t = _six_point_train(seed=2)
    rng = np.random.default_rng(4)
    ra_r, dec_r = _random_points(rng, 15)
    rows = _exposure_rows(jd1, ra_t, dec_t, candid0=1000)
    rows += _exposure_rows(jd1, ra_r, dec_r, x0=500.0, candid0=2000)
    rows.append(dict(rows[0], candid=9999))  # duplicate (jd, xpos, ypos)

    # Second exposure: same train shape, but 2 members carry an SSO name.
    ra_t2, dec_t2 = _six_point_train(seed=2)

    rows2 = _exposure_rows(jd2, ra_t2, dec_t2, candid0=3000)
    rows2[0]["ssnamenr"] = "2023 AB1"
    rows2[3]["ssnamenr"] = "2023 AB1"
    rows += rows2

    df = _alert_frame(rows)
    out = label_exposures(df)
    ids = out.tolist()
    assert ids[:6] == ["TRCK_20000101_180000_00"] * 6
    assert ids[6:21] == [""] * 15
    assert ids[21] == ""  # the duplicate
    assert ids[22:] == [""] * 6  # Fink cuts remove 2 members -> no train

    # Preregistered C1 train rule keeps the named members.
    out_c1 = label_exposures(df, cuts="c1").tolist()
    assert out_c1[22:] == ["TRCK_20000102_060000_00"] * 6
    assert out_c1[:6] == ["TRCK_20000101_180000_00"] * 6

    # Production pool (rb >= 0.55): a low-rb train member drops out.
    df_rb = df.copy()
    df_rb.loc[df_rb.index[1], "rb"] = 0.1
    out_rb = label_exposures(df_rb, cuts="fink_rb").tolist()
    assert out_rb[1] == ""
    assert out_rb[0] == out_rb[2] == "TRCK_20000101_180000_00"
    assert sum(1 for x in out_rb[:6] if x) == 5
