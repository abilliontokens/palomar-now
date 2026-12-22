"""Earth-shadow geometry, implementation A: Guy Nir's `earthshadow` (v1.0.5).

The independent implementation B is `shadow_indep.py`; plan rule 3 requires both to agree
on test points before any shadow result counts.

Frames: `earthshadow.dist_from_shadow_center` labels its input RA/Dec as CIRS, but it only takes
their unit vector, adds the observer's GCRS position, and labels the result GCRS. The numbers it
is given are therefore used on GCRS axes, which are the ICRS axes. ZTF and POSS-I positions are
ICRS, so they are passed unchanged (annual aberration, <= 20 arcsec, is ignored). Converting them
to CIRS first would be wrong: it rotates every sightline by the precession since J2000.

The library's shadow is the cylinder of Earth's radius: a point at geocentric distance R is dark
when its geocentric angle from the anti-solar point is below asin(6371 km / R). It has no umbra
cone, penumbra or atmosphere; those live in implementation B.
"""
from __future__ import annotations

import numpy as np
import astropy.units as u
from astropy.coordinates import EarthLocation
from astropy.time import Time

import earthshadow as es

GEO_RADIUS_KM = 42164.0
# Same site as implementation B (ZTF / P48, Palomar).
PALOMAR = EarthLocation.from_geodetic(lon=-116.8650 * u.deg, lat=33.3563 * u.deg, height=1712 * u.m)


def shadow_radius_deg(orbit_radius_km: float = GEO_RADIUS_KM) -> float:
    """Geocentric half-angle of the cylindrical shadow at this orbit radius."""
    return float(es.get_shadow_radius(orbit=orbit_radius_km * u.km).to_value(u.deg))


def dist_from_center_deg(ra_deg, dec_deg, jd, orbit_radius_km: float = GEO_RADIUS_KM,
                         site: EarthLocation = PALOMAR) -> np.ndarray:
    """Geocentric angle (deg) between the anti-solar point and the point where each ICRS
    sightline reaches `orbit_radius_km`. Inputs broadcast; rows sharing a JD are computed together."""
    ra, dec, jd = np.broadcast_arrays(np.asarray(ra_deg, float), np.asarray(dec_deg, float),
                                      np.asarray(jd, float))
    ra, dec, jd = ra.ravel(), dec.ravel(), jd.ravel()
    out = np.empty(ra.shape)
    uniq, inv = np.unique(jd, return_inverse=True)
    for k, t_jd in enumerate(uniq):
        sel = inv == k
        t = Time(t_jd, format="jd", scale="utc")
        dist = es.dist_from_shadow_center(ra[sel].copy(), dec[sel].copy(), time=t,
                                          orbit=orbit_radius_km * u.km, obs=site)
        out[sel] = np.atleast_1d(dist.to_value(u.deg))
    return out


def in_shadow(ra_deg, dec_deg, jd, orbit_radius_km: float = GEO_RADIUS_KM,
              site: EarthLocation = PALOMAR) -> np.ndarray:
    """True where the sightline's point at `orbit_radius_km` is inside the cylindrical shadow."""
    return dist_from_center_deg(ra_deg, dec_deg, jd, orbit_radius_km, site) < shadow_radius_deg(orbit_radius_km)
