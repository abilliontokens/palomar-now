"""Tests for shadow_indep, the from-scratch Earth-shadow implementation.

Run with the project venv:  .venv/Scripts/python -m pytest src/test_shadow_indep.py
"""

import numpy as np
import pytest
import astropy.units as u
from astropy.coordinates import GCRS, ICRS, SkyCoord
from astropy.time import Time

from shadow_indep import antisolar_point, shadow_state

# Local-midnight-ish epochs near the solstices (Palomar solar midnight is
# ~07:47 UTC).  Exactness of the clock time is not important for test 1:
# the sightline is aimed at the computed anti-solar point itself.
JD_DEC_SOLSTICE_MIDNIGHT = Time("2024-12-22 07:47:00", scale="utc").jd
JD_EQUINOX = Time("2024-03-20 12:00:00", scale="utc").jd

RE_KM = 6371.0
RS_KM = 696_000.0
GEO_KM = 42164.0


def _gcrs_unit_to_icrs_ra_dec(unit_gcrs, jd):
    """Convert a GCRS unit vector (3,) to ICRS RA/Dec (deg) at epoch jd.

    Direction-only (spherical, no distance) so the frame transform is a
    pure rotation; a finite-distance cartesian vector would pick up the
    geocentre->barycentre translation when going to ICRS.
    """
    time = Time(jd, format="jd", scale="utc")
    unit = np.asarray(unit_gcrs, dtype=float)
    unit = unit / np.linalg.norm(unit)
    ra_gcrs = np.degrees(np.arctan2(unit[1], unit[0])) % 360.0
    dec_gcrs = np.degrees(np.arcsin(np.clip(unit[2], -1.0, 1.0)))
    coord = SkyCoord(ra_gcrs * u.deg, dec_gcrs * u.deg, frame=GCRS(obstime=time))
    icrs = coord.transform_to(ICRS())
    return float(icrs.ra.deg), float(icrs.dec.deg)


def _direction_at_angle_from_antisolar(theta_deg, jd):
    """ICRS RA/Dec of the direction theta_deg from the anti-solar point,
    rotated toward the north celestial pole (GCRS +z) in the meridian plane."""
    ra_a, dec_a = antisolar_point(jd)
    time = Time(jd, format="jd", scale="utc")
    anti_icrs = SkyCoord(float(ra_a) * u.deg, float(dec_a) * u.deg, frame="icrs")
    a = anti_icrs.transform_to(GCRS(obstime=time)).cartesian.xyz.value.astype(float)
    a = a / np.linalg.norm(a)
    pole = np.array([0.0, 0.0, 1.0])
    e1 = pole - np.dot(pole, a) * a
    e1 = e1 / np.linalg.norm(e1)
    th = np.radians(theta_deg)
    unit = np.cos(th) * a + np.sin(th) * e1
    return _gcrs_unit_to_icrs_ra_dec(unit, jd)


def _geocentric_half_angle_deg(orbit_radius_km, jd):
    """Bisect shadow_state (observer at geocentre) for the umbra boundary
    angle from the anti-solar axis, scanning toward the celestial pole."""
    def in_umbra(theta):
        ra, dec = _direction_at_angle_from_antisolar(theta, jd)
        res = shadow_state(ra, dec, jd, orbit_radius_km=orbit_radius_km, geocentric=True)
        return res.state[0] == "umbra"

    lo, hi = 0.0, 1.0
    assert in_umbra(lo)
    while in_umbra(hi):
        lo, hi = hi, 2.0 * hi
        assert hi < 90.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if in_umbra(mid):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def test_antisolar_sightline_at_solstice_midnight_is_umbra_at_geo():
    ra, dec = antisolar_point(JD_DEC_SOLSTICE_MIDNIGHT)
    res = shadow_state(float(ra), float(dec), JD_DEC_SOLSTICE_MIDNIGHT)  # Palomar, GEO defaults
    assert res.state[0] == "umbra"
    assert res.depth_umbra_km[0] > 0.0
    assert res.ang_from_antisolar_deg[0] < 0.01
    assert res.reachable[0]


def test_far_from_antisolar_is_sunlit():
    ra_a, dec_a = antisolar_point(JD_DEC_SOLSTICE_MIDNIGHT)
    ra_sun = (float(ra_a) + 180.0) % 360.0  # toward the Sun itself
    dec_sun = -float(dec_a)
    res = shadow_state(ra_sun, dec_sun, JD_DEC_SOLSTICE_MIDNIGHT)
    assert res.state[0] == "sunlit"
    assert res.depth_umbra_km[0] < 0.0
    assert res.ang_from_antisolar_deg[0] > 170.0


def test_geocentric_umbra_half_angle_at_geo_equinox():
    theta_scan = _geocentric_half_angle_deg(GEO_KM, JD_EQUINOX)
    # Independent analytic expectation: a geocentric point at radius R and
    # angle theta from the axis is on the umbra cone when
    #     R sin(theta) = R_e - R cos(theta) * (R_s - R_e)/D.
    ra, dec = antisolar_point(JD_EQUINOX)
    probe = shadow_state(float(ra), float(dec), JD_EQUINOX, geocentric=True)
    d_sun = float(probe.sun_distance_km[0])

    def gap(theta_deg):
        th = np.radians(theta_deg)
        return GEO_KM * np.sin(th) - (RE_KM - GEO_KM * np.cos(th) * (RS_KM - RE_KM) / d_sun)

    lo, hi = 0.0, 20.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if gap(mid) < 0:
            lo = mid
        else:
            hi = mid
    theta_expected = 0.5 * (lo + hi)

    assert theta_scan == pytest.approx(theta_expected, abs=0.05)
    # The textbook cylinder estimate asin(R_e/R) minus the cone correction:
    cylinder = np.degrees(np.arcsin(RE_KM / GEO_KM))
    assert 0.1 < cylinder - theta_expected < 0.4  # correction is real but small


def test_shadow_widens_at_low_altitude():
    theta_geo = _geocentric_half_angle_deg(GEO_KM, JD_EQUINOX)
    theta_low = _geocentric_half_angle_deg(8371.0, JD_EQUINOX)  # 2000 km altitude
    assert theta_low > theta_geo + 5.0


def test_atmosphere_param_widens_umbra_by_thatamount():
    ra, dec = antisolar_point(JD_DEC_SOLSTICE_MIDNIGHT)
    geo = shadow_state(float(ra), float(dec), JD_DEC_SOLSTICE_MIDNIGHT, atmosphere_km=0.0)
    atmo = shadow_state(float(ra), float(dec), JD_DEC_SOLSTICE_MIDNIGHT, atmosphere_km=20.0)
    # Same point: umbra radius grows by ~20 km (plus a negligible slope term).
    assert float(atmo.depth_umbra_km[0] - geo.depth_umbra_km[0]) == pytest.approx(20.0, abs=0.5)
    assert atmo.state[0] == geo.state[0] == "umbra"


def test_vectorised_broadcast_and_penumbra_band():
    # Three sightlines at one epoch: on-axis, far off-axis, and one placed
    # angularly between the GEO umbra and penumbra boundaries (geocentric).
    ras, decs = [], []
    for theta in (0.0, 45.0, 8.6):  # 8.6 deg: just outside the ~8.43 deg umbra, inside penumbra
        ra, dec = _direction_at_angle_from_antisolar(theta, JD_EQUINOX)
        ras.append(ra)
        decs.append(dec)
    res = shadow_state(np.array(ras), np.array(decs), JD_EQUINOX, geocentric=True)
    assert res.state.shape == (3,)
    assert res.state[0] == "umbra"
    assert res.state[1] == "sunlit"
    assert res.state[2] == "penumbra"
    assert res.depth_umbra_km[2] < 0.0
