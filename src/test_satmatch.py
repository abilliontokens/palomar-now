"""Tests for tle_store and satmatch (synthetic, fast, < 30 s).

Run: pytest src/test_satmatch.py
"""
import numpy as np
import pytest

import satmatch
import tle_store

# ISS TLE, epoch 2024-01-01 12:00 UTC.
ISS_L1 = "1 25544U 98067A   24001.50000000  .00023775  00000+0  10218-3 0  9991"
ISS_L2 = "2 25544  51.6416 247.5107 0006703  69.9862  25.2906 15.72147196123457"
JD_2024 = 2460311.0  # 2024-01-01 12:00 UTC


def _iss_matcher():
    return satmatch.ExposureMatcher.from_tle_lines(
        [25544], [2460310.5], [ISS_L1], [ISS_L2]
    )


def _unit_to_radec(u):
    ra = np.degrees(np.arctan2(u[..., 1], u[..., 0])) % 360.0
    dec = np.degrees(np.arcsin(np.clip(u[..., 2], -1, 1)))
    return ra, dec


def _angsep_arcsec(ra1, dec1, ra2, dec2):
    u1 = satmatch.radec_to_unit(ra1, dec1)
    u2 = satmatch.radec_to_unit(ra2, dec2)
    return np.degrees(np.arccos(np.clip(np.sum(u1 * u2, axis=-1), -1, 1))) * 3600.0


def test_epoch_jd_and_alpha5():
    # 2024 day 1.5 = 2024-01-01 12:00 UTC = JD 2460311.0
    assert tle_store.epoch_jd_from_line1(ISS_L1) == pytest.approx(2460311.0, abs=1e-9)
    # 2019 day 365.39.. (sample from tle2019 bundle) -> 2019-12-31 + 0.39
    l1 = "1 43875U 18110B   18365.39096042  .00000068  00000-0  00000+0 0   190"
    assert tle_store.epoch_jd_from_line1(l1) == pytest.approx(2458483.5 + 0.39096042, abs=1e-7)
    assert tle_store.alpha5_to_norad("25544") == 25544
    assert tle_store.alpha5_to_norad("    5") == 5
    # Alpha-5 round trip via sgp4's encoder/decoder if available
    try:
        from sgp4.alpha5 import from_alpha5, to_alpha5

        for n in (5, 25544, 99999, 123456, 234567):
            assert tle_store.alpha5_to_norad(to_alpha5(n)) == n
            assert from_alpha5(to_alpha5(n)) == n
    except ImportError:
        pytest.skip("sgp4 alpha5 module unavailable")


def test_iter_tle_pairs_backslash_and_junk():
    lines = [
        "ISS (ZARYA)",
        ISS_L1 + "\\",
        ISS_L2,
        "",
        "1 00005U 58002B   21002.22535902 -.00000079  00000-0 -10447-3 0  9990",
        "2 00005  34.2494 335.9024 1846837 166.8972 198.7150 10.84864333226848",
    ]
    pairs = list(tle_store.iter_tle_pairs(lines))
    assert [p[0] for p in pairs] == [25544, 5]
    assert pairs[0][2] == ISS_L1  # backslash stripped
    assert pairs[0][1] == pytest.approx(2460311.0, abs=1e-9)


def test_iss_matches_skyfield_topocentric():
    skyfield = pytest.importorskip("skyfield")
    from skyfield.api import EarthSatellite, Topos, load

    matcher = _iss_matcher()
    # our topocentric RA/Dec at JD_2024 (geometric, light-time applied by default;
    # disable it for the instantaneous skyfield subtraction comparison)
    tr = satmatch.propagate_tracks(
        matcher.satrec_array, matcher.norad_ids, [JD_2024], apply_light_time=False
    )
    our_ra, our_dec = _unit_to_radec(tr.unit[0, 0])
    rng_ours = float(tr.range_km[0, 0])

    ts = load.timescale()
    sat = EarthSatellite(ISS_L1, ISS_L2, "ISS", ts)
    t = ts.utc(2024, 1, 1, 12, 0, 0)
    obs = Topos(
        latitude_degrees=satmatch.PALOMAR_LAT_DEG,
        longitude_degrees=satmatch.PALOMAR_LON_DEG,
        elevation_m=satmatch.PALOMAR_HEIGHT_M,
    )
    topo = sat.at(t) - obs.at(t)
    ra, dec, dist = topo.radec()
    sep = _angsep_arcsec(our_ra, our_dec, ra.hours * 15.0, dec.degrees)
    assert sep < 10.0, f"ISS topocentric separation {sep:.2f} arcsec"
    assert abs(rng_ours - dist.km) < 1.0


def test_synthetic_flash_on_track_matches():
    matcher = _iss_matcher()
    # place a flash exactly on the propagated track at mid-exposure
    tr = satmatch.propagate_tracks(
        matcher.satrec_array, matcher.norad_ids, [JD_2024 + 15 / 86400.0]
    )
    ra, dec = _unit_to_radec(tr.unit[0, 0])
    out = matcher.match(JD_2024, 30.0, [float(ra)], [float(dec)])
    row = out.iloc[0]
    assert int(row.norad_id) == 25544
    assert row.d_x_deg * 3600.0 < 1.0  # < 1 arcsec cross-track
    assert row.d_a_deg < 1e-9
    assert 300.0 < row.altitude_km < 600.0  # ISS regime



def test_build_snapshots_unsorted_input(tmp_path):
    # unsorted epochs: newer set first, older second; snapshot must keep newest <= day end
    newer = ISS_L1
    older_l1 = "1 25544U 98067A   24001.40000000  .00023775  00000+0  10218-3 0  9991"
    src = tmp_path / "src.txt"
    src.write_text("\n".join([newer, ISS_L2, older_l1, ISS_L2, ""]))
    from datetime import date

    out = tmp_path / "snaps"
    summary = tle_store.build_snapshots([src], out, date(2023, 12, 31), date(2024, 1, 2))
    assert summary["days_written"] == 3
    snap = tle_store.load_snapshot_day(out, date(2024, 1, 1))
    assert len(snap) == 1
    assert float(snap.epoch_jd.iloc[0]) == pytest.approx(2460311.0, abs=1e-9)
    store = tle_store.TLEStore(out)
    got = store.asof(2460311.0)
    assert list(got["norad_id"]) == [25544]
    # resumable: second run writes nothing new
    summary2 = tle_store.build_snapshots([src], out, date(2023, 12, 31), date(2024, 1, 2))
    assert summary2["days_written"] == 0 and summary2["days_skipped_existing"] == 3

def test_time_shifted_flash_does_not_match():
    matcher = _iss_matcher()
    tr = satmatch.propagate_tracks(
        matcher.satrec_array, matcher.norad_ids, [JD_2024 + 15 / 86400.0]
    )
    ra, dec = _unit_to_radec(tr.unit[0, 0])
    # same flash position, but exposure 2 h later: ISS is elsewhere on the sky
    out = matcher.match(JD_2024 + 2 / 24.0, 30.0, [float(ra)], [float(dec)])
    row = out.iloc[0]
    assert int(row.norad_id) == -1 or (row.d_x_deg > 0.1 and row.d_a_deg > 0.1)


def test_fine_track_between_nodes_and_offset():
    matcher = _iss_matcher()
    times = JD_2024 + np.arange(0.0, 31.0, 1.0) / 86400.0
    fine = matcher.track_fine(0, times)  # (31,3)
    # flash exactly at the +7 s sample (between coarse start/mid/end nodes)
    dx, da, frac, angc = satmatch.polyline_distances(fine[7], fine)
    assert dx[0] * 3600.0 < 1.0
    assert da[0] < 1e-9
    # flash offset perpendicular to the track by 0.1 deg at +7 s
    u = fine[7]
    tang = fine[8] - fine[6]
    tang = tang / np.linalg.norm(tang)
    tang = tang - (tang @ u) * u
    tang = tang / np.linalg.norm(tang)
    en = np.cross(u, tang)
    en = en / np.linalg.norm(en)
    off = np.radians(0.1)
    f = np.cos(off) * u + np.sin(off) * en
    dx, da, frac, angc = satmatch.polyline_distances(f, fine)
    assert dx[0] == pytest.approx(0.1, abs=0.01)
    assert da[0] < 1e-3


def test_nan_track_never_scores_zero():
    # Regression: SGP4-failed (NaN) track points must yield NaN distances,
    # never dx=0 (the plane-normal fallback previously produced dx=0).
    a = satmatch.radec_to_unit(0.0, 0.0)[None, :]
    b = satmatch.radec_to_unit(5.0, 0.0)[None, :]
    nan_pt = np.full((1, 3), np.nan)
    track = np.stack([a, nan_pt, b], axis=1)  # mid point NaN -> both segments invalid
    f = satmatch.radec_to_unit(2.5, 0.0)
    dx, da, frac, angc = satmatch.segment_distances(f, track)
    assert np.isnan(dx[0, 0]) and np.isnan(da[0, 0]) and np.isnan(angc[0, 0])
    # polyline with one good segment and one NaN segment still matches on the good segment
    track_k = np.vstack([a, b, nan_pt])
    dx, da, frac, angc = satmatch.polyline_distances(f, track_k)
    assert dx[0] == pytest.approx(0.0, abs=1e-9)
    # all-NaN polyline -> NaN, not inf/0
    dx, da, frac, angc = satmatch.polyline_distances(f, np.full((4, 3), np.nan))
    assert np.isnan(dx[0]) and np.isnan(da[0])


def test_segment_distances_geometry():
    # track along equator from RA 0..10 deg (start/mid/end), flash 0.5 deg north at RA 5
    a = satmatch.radec_to_unit(0.0, 0.0)[None, :]
    b = satmatch.radec_to_unit(5.0, 0.0)[None, :]
    c = satmatch.radec_to_unit(10.0, 0.0)[None, :]
    track = np.stack([a, b, c], axis=1)
    f = satmatch.radec_to_unit(5.0, 0.5)
    dx, da, frac, angc = satmatch.segment_distances(f, track)
    assert dx[0, 0] == pytest.approx(0.5, abs=1e-6)
    assert da[0, 0] == pytest.approx(0.0, abs=1e-9)
    # beyond the end by 2 deg along track, on the great circle
    f2 = satmatch.radec_to_unit(12.0, 0.0)
    dx2, da2, _, _ = satmatch.segment_distances(f2, track)
    assert dx2[0, 0] == pytest.approx(0.0, abs=1e-6)
    assert da2[0, 0] == pytest.approx(2.0, abs=1e-6)
