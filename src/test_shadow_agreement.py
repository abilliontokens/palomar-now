"""Plan rule 3: the two shadow implementations must agree before any shadow result counts.

Both compute the geocentric angle between the anti-solar direction and the point where the
Palomar sightline reaches the orbit sphere; that is the quantity compared here. Their shadow
models differ on purpose (earthshadow: cylinder; shadow_indep: cone), so classification is
compared on the shared cylinder criterion.

Only sightlines above ZTF's pointing limit are compared: for a sightline below the horizon
earthshadow takes the intersection behind the observer, while shadow_indep takes the one ahead.
Neither is observable, and the pipeline drops such pointings.
"""
import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import AltAz, SkyCoord
from astropy.time import Time

import shadow_es
import shadow_indep

RNG = np.random.default_rng(20261222)
# Nights spread over the ZTF era and one POSS-I-era date (Q4 runs the same code on 1950s plates).
JDS = np.concatenate([
    Time("2018-06-01T08:00:00").jd + RNG.uniform(0, 8.5 * 365.25, 12).round() + RNG.uniform(-0.2, 0.2, 12),
    [Time("1952-03-20T08:00:00").jd],
])


def _above_horizon(ra, dec, jd, min_alt_deg=10.0):
    frame = AltAz(obstime=Time(jd, format="jd"), location=shadow_es.PALOMAR)
    return SkyCoord(ra * u.deg, dec * u.deg).transform_to(frame).alt.deg > min_alt_deg


@pytest.mark.parametrize("orbit_km", [8371.0, 16371.0, 26371.0, 42164.0])
def test_geocentric_angle_agrees(orbit_km):
    for jd in JDS:
        ra_as, dec_as = shadow_indep.antisolar_point(jd)
        # Points concentrated near the shadow (where the classification matters) plus all-sky ones.
        ra = np.concatenate([ra_as + RNG.normal(0, 12, 150), RNG.uniform(0, 360, 50)]) % 360
        dec = np.clip(np.concatenate([dec_as + RNG.normal(0, 12, 150), RNG.uniform(-30, 90, 50)]), -89, 89)
        up = _above_horizon(ra, dec, jd)
        ra, dec = ra[up], dec[up]
        a = shadow_es.dist_from_center_deg(ra, dec, jd, orbit_km)
        res = shadow_indep.shadow_state(ra, dec, jd, orbit_radius_km=orbit_km)
        ok = res.reachable
        assert ok.all()
        diff = np.abs(a - res.ang_geocentric_deg)
        assert diff.max() < 0.01, f"jd={jd} orbit={orbit_km}: max diff {diff.max():.4f} deg"


def test_cylinder_classification_agrees():
    radius = shadow_es.shadow_radius_deg()
    for jd in JDS:
        ra_as, dec_as = shadow_indep.antisolar_point(jd)
        ra = (ra_as + RNG.normal(0, 8, 300)) % 360
        dec = np.clip(dec_as + RNG.normal(0, 8, 300), -89, 89)
        up = _above_horizon(ra, dec, jd)
        ra, dec = ra[up], dec[up]
        a = shadow_es.in_shadow(ra, dec, jd)
        b = shadow_indep.shadow_state(ra, dec, jd).ang_geocentric_deg < radius
        assert (a == b).mean() > 0.995
