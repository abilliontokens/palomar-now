"""Independent Earth-shadow classification, derived from first principles.

This is the "second implementation" required by plan rule 3 of the
Palomar Now study (see ``docs/plan.md``).  It was written by deriving the
geometry below directly; it does not use, wrap, or copy Guy Nir's
``earthshadow`` package or any other shadow library.  Astropy is used
only for time scales, coordinate frames, the observer's geocentric
position, and the Sun's ephemeris (the built-in ephemeris).

Geometry
--------
Work in a geocentric equatorial Cartesian frame (GCRS, km).  For each
observation we need

* ``r_obs``   -- the observer's geocentric position vector (Palomar by
  default; zero if ``geocentric=True``),
* ``u``       -- the unit vector along the telescope's line of sight,
  taken from the input ICRS RA/Dec and rotated into GCRS at the
  observation epoch (the ICRS->GCRS rotation is small but real:
  precession alone is ~0.1 deg by the mid-2020s, which matters when
  comparing a ~8.7 deg umbra half-angle to 0.05 deg),
* ``s``       -- the geocentric Sun position vector at that epoch
  (``astropy.coordinates.get_sun``, built-in ephemeris; aberration-free
  geometric direction and distance -- light-travel/aberration shifts
  of order arcseconds are irrelevant against degree-scale cones).  The
  shadow axis is the anti-solar direction ``a = -s/|s|``.

An object at geocentric distance ``orbit_radius_km`` seen along this
sightline sits at the *outward* intersection of the ray
``r_obs + t u`` (``t > 0``) with the sphere ``|r| = orbit_radius_km``
about Earth's centre::

    t = -(r_obs . u) + sqrt((r_obs . u)^2 - |r_obs|^2 + R_orbit^2)

(the larger root; the observer is inside the sphere for any sane
orbit radius, so this root is positive).  Call that point ``P``.

Decompose ``P`` along the shadow axis: ``z = P . a`` (distance behind
Earth along the anti-solar axis) and ``rho = |P - z a|`` (perpendicular
distance from the axis).

The Sun's finite disk makes the shadow a cone, not a cylinder.  In the
meridional plane containing the axis, using axial coordinate ``z`` and
radial coordinate ``rho`` (Earth centre at the origin, Sun centre at
``z = -D`` with ``D = |s|``):

* The *umbral* boundary is the straight ray tangent to the top of both
  the Sun (radius ``R_s`` at ``z = -D``) and the Earth (effective radius
  ``R_e`` at ``z = 0``).  It reaches ``rho_u(z) = R_e - z (R_s - R_e)/D``:
  the umbra *shrinks* slowly behind Earth (slope ~ (696000-6371)/1 AU
  ~ 0.0046, i.e. ~195 km narrower at GEO), and closes at the cone apex
  ``z = R_e D / (R_s - R_e)`` ~ 1.4 million km.
* The *penumbral* outer boundary is the ray tangent to the top of the
  Earth and the *bottom* of the Sun: ``rho_p(z) = R_e + z (R_s + R_e)/D``,
  which *widens* behind Earth at about the same rate.

Classification of ``P``:

* ``z <= 0``                       -> ``'sunlit'`` (sunward of Earth's
  centre plane; the shadow is cast only anti-sunward),
* ``rho <= rho_u(z)``              -> ``'umbra'`` (the whole solar disk
  is occulted -- fully dark in the geometric model),
* ``rho_u(z) < rho <= rho_p(z)``   -> ``'penumbra'`` (part of the Sun
  is visible),
* otherwise                        -> ``'sunlit'``.

If the sightline never reaches the orbit sphere (possible only if
``orbit_radius_km <= |r_obs|``), the state is ``'unreachable'``.

The returned signed ``depth_umbra_km`` is ``rho_u(z) - rho`` for
``z > 0``: positive depths are kilometres inside the umbra boundary,
negative depths are kilometres outside it (still penumbral while
``rho <= rho_p(z)``).  For ``z <= 0`` the depth is defined as
``-(rho + |z| (R_s - R_e)/D)`` so that ``depth > 0`` holds exactly for
umbra points; it jumps at ``z = 0`` because the shadow volume is capped
by Earth's disk there.

Assumptions and knobs
---------------------
* Spherical Earth and Sun, straight-line rays, no atmospheric refraction
  or extinction, no oblateness, no lunar shadow.  Earth is a sphere of
  radius ``earth_radius_km`` (default 6371 km, a mean radius) *plus*
  ``atmosphere_km``.  The geometric default is ``atmosphere_km = 0``.
  To approximate the *fully dark* shadow as used in the literature --
  sunlight refracted through the atmosphere is strongly absorbed and
  scattered, leaving only an effective radius a few tens of km larger
  than the solid Earth (values around +20 km are commonly discussed
  for the opaque-atmosphere radius) -- pass e.g.
  ``atmosphere_km=20``.  This widens both cone boundaries by that
  amount (and steepens the umbra slope negligibly).
* ``solar_radius_km`` defaults to 696,000 km.
* The observer offset from Earth's centre is included (it matters at
  GEO: Palomar is ~6,370 km from the geocentre, ~15% of the GEO radius).
  Pass ``geocentric=True`` to put the observer at Earth's centre, which
  the tests use to check the analytic geocentric cone angle.
* Input RA/Dec are ICRS (J2000), as in survey catalogues; ``jd`` is
  Julian Date in UTC.  Inputs may be scalars or broadcastable arrays;
  results are always 1-D arrays in broadcast order.

This module answers "is the airspace at this geocentric distance along
this sightline sunlit?" -- it says nothing about whether a particular
object *at* that point would glint, which also depends on the object's
orientation and phase angle.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

import astropy.units as u
from astropy.coordinates import (
    EarthLocation,
    GCRS,
    ICRS,
    SkyCoord,
    get_sun,
    solar_system_ephemeris,
)
from astropy.time import Time

__all__ = [
    "PALOMAR_LAT_DEG",
    "PALOMAR_LON_DEG",
    "PALOMAR_HEIGHT_M",
    "SOLAR_RADIUS_KM",
    "ShadowResult",
    "antisolar_point",
    "shadow_state",
]

PALOMAR_LAT_DEG = 33.3563
PALOMAR_LON_DEG = -116.8650
PALOMAR_HEIGHT_M = 1712.0

SOLAR_RADIUS_KM = 696_000.0


@dataclass(frozen=True)
class ShadowResult:
    """Per-sightline shadow classification (all fields are 1-D arrays)."""

    state: np.ndarray  # 'umbra' | 'penumbra' | 'sunlit' | 'unreachable'
    depth_umbra_km: np.ndarray  # >0 inside umbra, <0 outside (see module docstring)
    ang_from_antisolar_deg: np.ndarray  # angle sightline->anti-solar dir (topocentric)
    ang_geocentric_deg: np.ndarray  # angle geocentre->P vs anti-solar dir
    axial_km: np.ndarray  # z = P . a
    rho_km: np.ndarray  # perpendicular distance from shadow axis
    umbra_radius_km: np.ndarray  # rho_u(z) at each point's z
    penumbra_radius_km: np.ndarray  # rho_p(z) at each point's z
    range_km: np.ndarray  # t, observer->P distance along sightline
    sun_distance_km: np.ndarray  # |s| at each epoch
    reachable: np.ndarray  # whether the sightline reaches the orbit sphere


def _broadcast_inputs(ra_deg, dec_deg, jd):
    ra, dec, t = np.broadcast_arrays(
        np.asarray(ra_deg, dtype=float),
        np.asarray(dec_deg, dtype=float),
        np.asarray(jd, dtype=float),
    )
    return ra.ravel(), dec.ravel(), t.ravel()


def _sun_pos_gcrs_km(time: Time) -> np.ndarray:
    """Geocentric Sun position vectors (km), shape (N, 3), GCRS."""
    with solar_system_ephemeris.set("builtin"):
        xyz = get_sun(time).cartesian.xyz.to(u.km).value
    xyz = np.asarray(xyz, dtype=float)
    if xyz.ndim == 1:
        xyz = xyz.reshape(3, 1)
    return xyz.T  # (3, N) -> (N, 3)


def _observer_pos_gcrs_km(
    time: Time, lat_deg: float, lon_deg: float, height_m: float, geocentric: bool
) -> np.ndarray:
    """Observer geocentric position vectors (km), shape (N, 3), GCRS."""
    n = len(time)
    if geocentric:
        return np.zeros((n, 3))
    loc = EarthLocation.from_geodetic(
        lon=float(lon_deg) * u.deg, lat=float(lat_deg) * u.deg, height=float(height_m) * u.m
    )
    pos, _vel = loc.get_gcrs_posvel(time)
    xyz = np.asarray(pos.xyz.to(u.km).value, dtype=float)
    if xyz.ndim == 1:
        xyz = xyz.reshape(3, 1)
    return xyz.T



def _sightline_unit_gcrs(ra_deg: np.ndarray, dec_deg: np.ndarray, time: Time) -> np.ndarray:
    """Unit sightline vectors (N, 3) in GCRS from ICRS RA/Dec."""
    coord = SkyCoord(ra_deg * u.deg, dec_deg * u.deg, frame="icrs")
    gcrs = coord.transform_to(GCRS(obstime=time))
    xyz = np.asarray(gcrs.cartesian.xyz.value, dtype=float)
    if xyz.ndim == 1:
        xyz = xyz.reshape(3, 1)
    unit = xyz.T
    return unit / np.linalg.norm(unit, axis=1, keepdims=True)


def antisolar_point(jd):
    """RA/Dec (ICRS, degrees) of the anti-solar point as seen from Earth's centre.

    This is the direction exactly opposite the geocentric Sun at ``jd``
    (UTC Julian Date, scalar or array).  Returns ``(ra_deg, dec_deg)``
    arrays broadcast to the shape of ``jd``.
    """
    jd_arr = np.asarray(jd, dtype=float).ravel()
    time = Time(jd_arr, format="jd", scale="utc")
    sun = _sun_pos_gcrs_km(time)  # (N, 3) GCRS km
    anti = -sun / np.linalg.norm(sun, axis=1, keepdims=True)
    # Direction-only transform (no distance): a finite-distance GCRS
    # position transformed to ICRS would also get the geocentre->
    # barycentre translation applied, corrupting the direction.
    # Spherical coordinates carry no distance, so only the frame
    # rotation (precession/nutation at obstime) is applied.
    ra_gcrs = np.degrees(np.arctan2(anti[:, 1], anti[:, 0])) % 360.0
    dec_gcrs = np.degrees(np.arcsin(np.clip(anti[:, 2], -1.0, 1.0)))
    coord = SkyCoord(ra_gcrs * u.deg, dec_gcrs * u.deg, frame=GCRS(obstime=time))
    icrs = coord.transform_to(ICRS())
    shape = np.broadcast_shapes(np.asarray(jd).shape, ())
    return (
        np.asarray(icrs.ra.deg, dtype=float).reshape(shape),
        np.asarray(icrs.dec.deg, dtype=float).reshape(shape),
    )


def shadow_state(
    ra_deg,
    dec_deg,
    jd,
    orbit_radius_km: float = 42164.0,
    earth_radius_km: float = 6371.0,
    atmosphere_km: float = 0.0,
    solar_radius_km: float = SOLAR_RADIUS_KM,
    site_lat_deg: float = PALOMAR_LAT_DEG,
    site_lon_deg: float = PALOMAR_LON_DEG,
    site_height_m: float = PALOMAR_HEIGHT_M,
    geocentric: bool = False,
) -> ShadowResult:
    """Classify sightlines against Earth's shadow cone at a given orbit radius.

    Parameters
    ----------
    ra_deg, dec_deg : float or array_like
        ICRS (J2000) RA/Dec of the sightline(s) to test, degrees.
    jd : float or array_like
        Observation epoch(s), Julian Date UTC.  Broadcast against
        ``ra_deg``/``dec_deg``.
    orbit_radius_km : float
        Geocentric distance (sphere radius) at which to test the
        sightline; default 42,164 km (geostationary).
    earth_radius_km : float
        Geometric Earth radius for the cone; default 6371 km.
    atmosphere_km : float
        Added to ``earth_radius_km`` to form the effective opaque
        radius (default 0 = purely geometric; try ~20 km for the
        refractive/absorptive fringe that defines the fully dark
        shadow).
    solar_radius_km : float
        Solar radius for the cone tangents; default 696,000 km.
    site_lat_deg, site_lon_deg, site_height_m : float
        Observer geodetic coordinates; default Palomar Mountain.
    geocentric : bool
        If True, place the observer at Earth's centre instead of the
        site (useful for analytic checks).

    Returns
    -------
    ShadowResult with 1-D arrays of length = broadcast size.
    """
    ra, dec, jd_flat = _broadcast_inputs(ra_deg, dec_deg, jd)
    n = ra.size
    time = Time(jd_flat, format="jd", scale="utc")

    sun_pos = _sun_pos_gcrs_km(time)  # (N, 3) km, GCRS, geocentric
    sun_dist = np.linalg.norm(sun_pos, axis=1)
    axis = -sun_pos / sun_dist[:, None]  # anti-solar unit vectors a

    unit = _sightline_unit_gcrs(ra, dec, time)  # (N, 3)
    r_obs = _observer_pos_gcrs_km(time, site_lat_deg, site_lon_deg, site_height_m, geocentric)

    r_orbit = float(orbit_radius_km)
    r_eff = float(earth_radius_km) + float(atmosphere_km)
    r_sun = float(solar_radius_km)
    if r_orbit <= 0 or r_eff <= 0 or r_sun <= 0:
        raise ValueError("orbit_radius_km, earth_radius_km+atmosphere_km, solar_radius_km must be > 0")

    # Outward intersection of r_obs + t*u with |r| = r_orbit.
    b = np.einsum("ij,ij->i", r_obs, unit)
    c = np.einsum("ij,ij->i", r_obs, r_obs) - r_orbit**2
    disc = b * b - c
    reachable = disc >= 0.0
    t_range = np.where(reachable, -b + np.sqrt(np.maximum(disc, 0.0)), np.nan)
    # The larger root is the outward one; guard against a non-positive
    # root (observer outside the sphere pointing away).
    reachable &= t_range > 0.0
    t_range = np.where(reachable, t_range, np.nan)

    point = r_obs + np.where(reachable, t_range, 0.0)[:, None] * unit  # NaN-free dummy if unreachable
    z = np.einsum("ij,ij->i", point, axis)
    rho = np.linalg.norm(point - z[:, None] * axis, axis=1)

    slope_umbra = (r_sun - r_eff) / sun_dist  # cone convergences per km axial
    rho_umbra = r_eff - z * slope_umbra
    rho_penumbra = r_eff + z * (r_sun + r_eff) / sun_dist

    depth = np.where(z > 0.0, rho_umbra - rho, -(rho + np.abs(z) * slope_umbra))

    state = np.full(n, "sunlit", dtype="<U12")
    state[(z > 0.0) & (rho <= rho_penumbra)] = "penumbra"
    state[(z > 0.0) & (rho <= rho_umbra)] = "umbra"
    state[~reachable] = "unreachable"

    cos_ang = np.clip(np.einsum("ij,ij->i", unit, axis), -1.0, 1.0)
    ang_sightline = np.degrees(np.arccos(cos_ang))
    point_norm = np.linalg.norm(point, axis=1)
    cos_geo = np.clip(np.einsum("ij,ij->i", point / np.maximum(point_norm, 1e-30)[:, None], axis), -1.0, 1.0)
    ang_geo = np.degrees(np.arccos(cos_geo))

    nan = np.full(n, np.nan)
    return ShadowResult(
        state=state,
        depth_umbra_km=np.where(reachable, depth, nan),
        ang_from_antisolar_deg=ang_sightline,
        ang_geocentric_deg=np.where(reachable, ang_geo, nan),
        axial_km=np.where(reachable, z, nan),
        rho_km=np.where(reachable, rho, nan),
        umbra_radius_km=np.where(reachable, rho_umbra, nan),
        penumbra_radius_km=np.where(reachable, rho_penumbra, nan),
        range_km=t_range,
        sun_distance_km=sun_dist,
        reachable=reachable,
    )
