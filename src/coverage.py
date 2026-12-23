"""Image coverage: fraction of each ZTF quadrant image inside each shadow region.

Denominator per preregistration.md sections 2, 5 and 7: quadrant images
(`pid`) that produced at least one public alert (the alert-derived
``pids.parquet`` sets), joined on ``pid`` to IRSA ``ztf_current_meta_sci``
rows. Images with no alert row never enter. For every image we record its
spherical area, the Galactic-latitude band of its centre, and -- from a
7x7 grid of sightlines spanning the four IRSA corners at mid-exposure --
the fraction of the image inside each region:

- geometric umbra at orbit radii 42164 (primary), 8371, 16371, 26371 km,
- fully dark shadow (DFS): geocentric angle at least 2 deg inside the
  umbra edge at 42164 km (edge = geocentric umbra half-angle at 42164 km
  for that epoch; on a sphere that half-angle is a per-epoch constant),
- penumbra annulus at 42164 km (inside the penumbra cone, outside umbra),
- placebo umbra and DFS at 42164 km with the Sun direction rotated by
  +30 deg and by -30 deg in ecliptic longitude (preregistration sec. 8:
  same-size region displaced +-30 deg in ecliptic longitude).

Geometry kernel
---------------
``shadow_indep.shadow_state`` is the reference implementation but calls
astropy ephemerides/frame transforms per sightline, which cannot reach
the ~60-75 M quadrant images x 49 grid points x several regions of the
full run. This module therefore evaluates the *same* cone geometry with
a vectorised numpy kernel in mean-equator-of-date coordinates (a rigid
rotation of shadow_indep's inertial GCRS frame, so all dot products --
hence every classification -- are preserved up to:

- Sun direction: Meeus low-precision apparent longitude (accuracy
  ~0.01 deg), mean obliquity of date;
- sightlines: ICRS (J2000) precessed to mean-of-date with the Lieske
  (1976) IAU angles (nutation, ~0.005 deg, omitted);
- observer: WGS84 Palomar position from a polynomial GMST
  (IAU/Meeus; ~0.001 deg) -- no astropy call per image;
- Sun distance: two-body approximation from the true anomaly
  (relative error < 1e-5; only enters the cone slopes).

``src/test_shadow_stat.py`` checks state agreement with
``shadow_indep.shadow_state`` on random points. Throughput is measured
in ``docs/power_tests.md``; the runner below is chunked and resumable
(one output Parquet per chunk, written atomically, existing chunks are
skipped) so the full run splits over cores/machines by chunk.

Runner usage (server, from the repo root)::

    .venv/bin/python src/coverage.py --tuning-only --workers 8 \
        --out-dir data/coverage_tuning
    .venv/bin/python src/coverage.py --workers 8   # full sample, resumable
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

__all__ = [
    "RADII_KM",
    "REGIONS",
    "classify_sightlines",
    "compute_coverage",
    "ecliptic_lat_deg",
    "galactic_lat_deg",
    "image_area_deg2",
    "jd_to_ymd",
    "mid_exposure_jd",
    "run_coverage",
]

EARTH_RADIUS_KM = 6371.0
SOLAR_RADIUS_KM = 696_000.0
AU_KM = 149_597_870.7
PALOMAR_LAT_DEG = 33.3563
PALOMAR_LON_DEG = -116.8650
PALOMAR_HEIGHT_M = 1712.0

RADII_KM = (42164.0, 8371.0, 16371.0, 26371.0)
PRIMARY_RADIUS_KM = 42164.0
DFS_MARGIN_DEG = 2.0
# Placebo regions: the anti-solar axis rotated by these ecliptic-longitude
# offsets (deg). +-30 are the preregistered placebos; all twelve feed the
# empirical systematic-scatter calibration (shadow_stat.calibrated_significance).
PLACEBO_SHIFTS_DEG = (20.0, -20.0, 30.0, -30.0, 45.0, -45.0, 60.0, -60.0, 90.0, -90.0, 120.0, -120.0)


def placebo_tag(shift_deg: float) -> str:
    return f"{'p' if shift_deg > 0 else 'm'}{int(abs(shift_deg))}"


REGIONS = (
    [f"umbra_{int(r)}" for r in RADII_KM]
    + ["dfs_42164", "penumbra_42164"]
    + [
        f"placebo_{placebo_tag(s)}_{kind}_42164"
        for s in PLACEBO_SHIFTS_DEG
        for kind in ("umbra", "dfs")
    ]
)

# ICRS (J2000 equatorial) -> Galactic rotation matrix (Hipparcos/ESA 1997).
_EQ_TO_GAL = np.array(
    [
        [-0.0548755604, -0.8734370902, -0.4838350155],
        [0.4941094279, -0.4448296300, 0.7469822445],
        [-0.8676661490, -0.1980763734, 0.4559837762],
    ]
)

_GRID_N = 7


# --------------------------------------------------------------------------
# Small vectorised astronomy helpers (mean equator of date internally).
# --------------------------------------------------------------------------
def _precession_matrix_j2000_to_date(jd: np.ndarray) -> np.ndarray:
    """(N,3,3) rotation, ICRS/J2000 unit vectors -> mean equator of date.

    Lieske (1976) IAU precession angles zeta, z, theta as polynomials in
    Julian centuries T from J2000.0; matrix Rz(z) Ry(-theta) Rz(zeta)
    (verified against astropy FK5(equinox=date) to ~1e-5 deg).
    """
    t = (np.asarray(jd, dtype=float).ravel() - 2451545.0) / 36525.0
    zeta = np.radians((2306.2181 * t + 0.30188 * t**2 + 0.017998 * t**3) / 3600.0)
    z = np.radians((2306.2181 * t + 1.09468 * t**2 + 0.018203 * t**3) / 3600.0)
    theta = np.radians((2004.3109 * t - 0.42665 * t**2 - 0.041833 * t**3) / 3600.0)

    def rz(a):
        c, s = np.cos(a), np.sin(a)
        m = np.zeros((len(a), 3, 3))
        m[:, 0, 0], m[:, 0, 1] = c, -s
        m[:, 1, 0], m[:, 1, 1] = s, c
        m[:, 2, 2] = 1.0
        return m

    def ry(a):
        c, s = np.cos(a), np.sin(a)
        m = np.zeros((len(a), 3, 3))
        m[:, 0, 0], m[:, 0, 2] = c, s
        m[:, 1, 1] = 1.0
        m[:, 2, 0], m[:, 2, 2] = -s, c
        return m

    return rz(z) @ ry(-theta) @ rz(zeta)


def _sun_of_date(jd: np.ndarray):
    """Sun unit vector (mean-of-date equatorial), distance km. Meeus
    low-precision apparent longitude; mean obliquity of date."""
    jd = np.asarray(jd, dtype=float).ravel()
    t = (jd - 2451545.0) / 36525.0
    l0 = np.radians((280.46646 + t * (36000.76983 + 0.0003032 * t)) % 360.0)
    m = np.radians((357.52911 + t * (35999.05029 - 0.0001537 * t)) % 360.0)
    e = 0.016708634 - t * (0.000042037 + 0.0000001267 * t)
    c_deg = (
        (1.914602 - t * (0.004817 + 0.000014 * t)) * np.sin(m)
        + (0.019993 - 0.000101 * t) * np.sin(2 * m)
        + 0.000289 * np.sin(3 * m)
    )
    omega = np.radians(125.04 - 1934.136 * t)
    lam = l0 + np.radians(c_deg) - np.radians(0.00569) - np.radians(0.00478) * np.sin(omega)
    eps = np.radians(
        23.0 + (26.0 + (21.448 - t * (46.815 + t * (0.00059 - t * 0.001813))) / 60.0) / 60.0
    )
    v = m + np.radians(c_deg)  # true anomaly, good to ~0.01 deg
    r_au = 1.000001018 * (1.0 - e * e) / (1.0 + e * np.cos(v))
    unit = np.column_stack(
        [np.cos(lam), np.sin(lam) * np.cos(eps), np.sin(lam) * np.sin(eps)]
    )
    return unit, r_au * AU_KM, eps


def _gmst_deg(jd: np.ndarray) -> np.ndarray:
    jd = np.asarray(jd, dtype=float).ravel()
    t = (jd - 2451545.0) / 36525.0
    return (280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * t**2 - t**3 / 38710000.0) % 360.0


def _observer_of_date(jd: np.ndarray) -> np.ndarray:
    """Palomar geocentric position (km), mean-of-date equatorial axes."""
    jd = np.asarray(jd, dtype=float).ravel()
    lon = np.radians(_gmst_deg(jd) + PALOMAR_LON_DEG)
    lat = np.radians(PALOMAR_LAT_DEG)
    h = PALOMAR_HEIGHT_M / 1000.0
    a, f = 6378.137, 1.0 / 298.257
    e2 = f * (2.0 - f)
    n = a / np.sqrt(1.0 - e2 * np.sin(lat) ** 2)
    return np.column_stack(
        [
            (n + h) * np.cos(lat) * np.cos(lon),
            (n + h) * np.cos(lat) * np.sin(lon),
            np.full(len(jd), ((1.0 - e2) * n + h) * np.sin(lat)),
        ]
    )


def _rotate_about_axis(v: np.ndarray, axis: np.ndarray, angle_deg: float) -> np.ndarray:
    """Rodrigues rotation of rows of v about unit axis (broadcast rows)."""
    a = np.radians(angle_deg)
    axis = np.broadcast_to(axis, v.shape)
    cos_a, sin_a = np.cos(a), np.sin(a)
    return (
        v * cos_a
        + np.cross(axis, v) * sin_a
        + axis * np.einsum("...i,...i->...", axis, v)[..., None] * (1.0 - cos_a)
    )


def _umbra_edge_half_angle_deg(orbit_radius_km: float, sun_dist_km: np.ndarray) -> np.ndarray:
    """Geocentric half-angle of the umbra edge on the orbit sphere.

    Solves R sin(a) + slope * R cos(a) = R_earth with
    slope = (R_sun - R_earth)/D, i.e. sin(a + phi) = (R_earth/R)/cos(phi),
    phi = atan(slope). Valid while rho_umbra(z) >= 0 on the sphere.
    """
    slope = (SOLAR_RADIUS_KM - EARTH_RADIUS_KM) / np.asarray(sun_dist_km, dtype=float)
    phi = np.arctan(slope)
    val = (EARTH_RADIUS_KM / orbit_radius_km) / np.cos(phi)
    return np.degrees(np.arcsin(np.clip(val, -1.0, 1.0)) - phi)


def _classify_units(unit_of_date, obs_km, sun_unit, sun_dist_km, eps_rad):
    """Classify sightlines already in mean-of-date equatorial coordinates.

    unit_of_date: (...,3); obs_km / sun_unit / sun_dist_km / eps_rad are
    broadcastable to unit_of_date.shape[:-1]. Returns dict region -> bool
    array of shape unit_of_date.shape[:-1], plus ``ang_geocentric_deg``
    and ``reachable`` at the primary radius.
    """
    shape = unit_of_date.shape[:-1]
    u = unit_of_date.reshape(-1, 3)
    obs = np.broadcast_to(obs_km, shape + (3,)).reshape(-1, 3)
    sun = np.broadcast_to(sun_unit, shape + (3,)).reshape(-1, 3)
    dist = np.broadcast_to(np.asarray(sun_dist_km, dtype=float), shape).ravel()
    eps = np.broadcast_to(np.asarray(eps_rad, dtype=float), shape).ravel()

    # Anti-solar axes: real, and placebos (Sun rotated in ecliptic
    # longitude == axis rotated the same way about the ecliptic north pole
    # (0, -sin eps, cos eps) in of-date equatorial coords). Placebos are
    # evaluated at the primary radius only.
    pole = np.column_stack([np.zeros_like(eps), -np.sin(eps), np.cos(eps)])
    axes = {"real": -sun}
    for shift in PLACEBO_SHIFTS_DEG:
        axes[placebo_tag(shift)] = _rotate_about_axis(-sun, pole, shift)

    out = {}
    ang_geo_primary = None
    reachable_primary = None
    obs_sq = np.einsum("ij,ij->i", obs, obs)
    b = np.einsum("ij,ij->i", obs, u)
    for radius in RADII_KM:
        disc = b * b - (obs_sq - radius * radius)
        reachable = disc >= 0.0
        t_range = np.where(reachable, -b + np.sqrt(np.maximum(disc, 0.0)), np.nan)
        reachable &= t_range > 0.0
        point = obs + np.where(reachable, t_range, 0.0)[:, None] * u
        point_norm = np.linalg.norm(point, axis=1)
        point_unit = point / np.maximum(point_norm, 1e-30)[:, None]
        slope_u = (SOLAR_RADIUS_KM - EARTH_RADIUS_KM) / dist
        slope_p = (SOLAR_RADIUS_KM + EARTH_RADIUS_KM) / dist
        for tag, axis in axes.items():
            if tag != "real" and radius != PRIMARY_RADIUS_KM:
                continue
            z = np.einsum("ij,ij->i", point, axis)
            rho = np.linalg.norm(point - z[:, None] * axis, axis=1)
            rho_u = EARTH_RADIUS_KM - z * slope_u
            in_umbra = reachable & (z > 0.0) & (rho <= rho_u)
            prefix = "real_" if tag == "real" else f"placebo_{tag}_"
            if tag == "real" or radius == PRIMARY_RADIUS_KM:
                if tag == "real":
                    out[f"{prefix}umbra_{int(radius)}"] = in_umbra
                else:
                    out[f"{prefix}umbra_{int(radius)}"] = in_umbra
            if radius == PRIMARY_RADIUS_KM:
                rho_p = EARTH_RADIUS_KM + z * slope_p
                if tag == "real":
                    out["penumbra_42164"] = reachable & (z > 0.0) & (rho <= rho_p) & ~in_umbra
                    ang_geo = np.degrees(
                        np.arccos(np.clip(np.einsum("ij,ij->i", point_unit, axis), -1.0, 1.0))
                    )
                    ang_geo_primary = np.where(reachable, ang_geo, np.nan)
                    reachable_primary = reachable
                edge = _umbra_edge_half_angle_deg(radius, dist)
                ang_geo = np.degrees(
                    np.arccos(np.clip(np.einsum("ij,ij->i", point_unit, axis), -1.0, 1.0))
                )
                dfs = in_umbra & (ang_geo <= edge - DFS_MARGIN_DEG)
                if tag == "real":
                    out["dfs_42164"] = dfs
                else:
                    out[f"placebo_{tag}_dfs_42164"] = dfs
    # Map internal keys to the public REGIONS names.
    result = {}
    for name in REGIONS:
        key = name if (name.startswith("placebo_") or not name.startswith("umbra_")) else f"real_{name}"
        result[name] = out[key].reshape(shape)
    result["ang_geocentric_deg"] = ang_geo_primary.reshape(shape)
    result["reachable"] = reachable_primary.reshape(shape)
    return result


def classify_sightlines(ra_deg, dec_deg, jd_mid, chunk=200_000):
    """Region membership for arbitrary sightlines (ICRS RA/Dec, mid-exp JD).

    Vectorised; per-row ``jd_mid``. Returns dict region -> bool arrays
    (flat, broadcast length), plus ``ang_geocentric_deg`` (primary
    radius) and ``reachable``.
    """
    ra, dec, jd = np.broadcast_arrays(
        np.asarray(ra_deg, dtype=float), np.asarray(dec_deg, dtype=float), np.asarray(jd_mid, dtype=float)
    )
    ra, dec, jd = ra.ravel(), dec.ravel(), jd.ravel()
    cosd = np.cos(np.radians(dec))
    unit_j2000 = np.column_stack(
        [cosd * np.cos(np.radians(ra)), cosd * np.sin(np.radians(ra)), np.sin(np.radians(dec))]
    )
    parts = {name: [] for name in REGIONS}
    parts["ang_geocentric_deg"] = []
    parts["reachable"] = []
    for lo in range(0, len(jd), chunk):
        hi = lo + chunk
        sun_unit, dist, eps = _sun_of_date(jd[lo:hi])
        obs = _observer_of_date(jd[lo:hi])
        rot = _precession_matrix_j2000_to_date(jd[lo:hi])
        unit_od = np.einsum("nij,nj->ni", rot, unit_j2000[lo:hi])
        unit_od /= np.linalg.norm(unit_od, axis=1, keepdims=True)
        res = _classify_units(unit_od, obs, sun_unit, dist, eps)
        for key in parts:
            parts[key].append(res[key])
    return {k: np.concatenate(v) if v else np.empty(0) for k, v in parts.items()}


def mid_exposure_jd(jd_start, exptime_s):
    """Mid-exposure JD from exposure-start JD and exposure seconds."""
    return np.asarray(jd_start, dtype=float) + np.asarray(exptime_s, dtype=float) / 2.0 / 86400.0


def jd_to_ymd(jd):
    """Vectorised JD (UTC) -> (year, month, day) Gregorian (Richards'
    generic conversion, Gregorian constants)."""
    j = np.floor(np.asarray(jd, dtype=float).ravel() + 0.5).astype(np.int64)
    f = j + 1401 + (((4 * j + 274277) // 146097) * 3) // 4 - 38
    e = 4 * f + 3
    g = (e % 1461) // 4
    h = 5 * g + 2
    day = (h % 153) // 5 + 1
    month = ((h // 153 + 2) % 12) + 1
    year = e // 1461 - 4716 + (14 - month) // 12
    return year, month, day


def galactic_lat_deg(ra_deg, dec_deg):
    """Galactic latitude (deg) of ICRS directions via the J2000
    equatorial->Galactic rotation matrix."""
    ra, dec = np.radians(np.asarray(ra_deg, dtype=float)), np.radians(np.asarray(dec_deg, dtype=float))
    unit = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)
    gal = unit @ _EQ_TO_GAL.T
    return np.degrees(np.arcsin(np.clip(gal[..., 2], -1.0, 1.0)))


def _unit_from_radec(ra_deg, dec_deg):
    ra, dec = np.radians(np.asarray(ra_deg, dtype=float)), np.radians(np.asarray(dec_deg, dtype=float))
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def _solid_angle(a, b, c):
    """Signed solid angle (sr) of spherical triangle a,b,c (unit rows)."""
    num = np.einsum("...i,...i->...", a, np.cross(b, c))
    den = 1.0 + np.einsum("...i,...i->...", a, b) + np.einsum("...i,...i->...", b, c) + np.einsum("...i,...i->...", c, a)
    return 2.0 * np.arctan2(num, den)




def _grid_units(corner_units):
    """7x7 bilinear grid (on the sphere) spanning the corners.

    corner order: 1=(1,1), 2=(0,1), 3=(0,0), 4=(1,0) in (u,v).
    Returns (..., 49, 3) unit vectors (J2000 equatorial), v-major order.
    """
    # Cell-centre (midpoint-rule) offsets spanning the corner extent:
    # each sightline represents one of the 49 equal cells, giving an
    # O(h^2) area-fraction estimate (an endpoint grid showed a ~2%
    # bias against continuous uniform positions in power-test sims).
    offs = (np.arange(_GRID_N) + 0.5) / _GRID_N
    uu, vv = np.meshgrid(offs, offs)
    uu, vv = uu.ravel(), vv.ravel()
    w1 = uu * vv
    w2 = (1 - uu) * vv
    w3 = (1 - uu) * (1 - vv)
    w4 = uu * (1 - vv)
    c = corner_units
    p = (
        w1[None, :, None] * c[..., 0, :][..., None, :]
        + w2[None, :, None] * c[..., 1, :][..., None, :]
        + w3[None, :, None] * c[..., 2, :][..., None, :]
        + w4[None, :, None] * c[..., 3, :][..., None, :]
    )
    return p / np.linalg.norm(p, axis=-1, keepdims=True)


def _gal_band(abs_b_deg):
    return np.where(abs_b_deg < 15.0, 0, np.where(abs_b_deg < 30.0, 1, 2)).astype(np.int8)


def ecliptic_lat_deg(ra_deg, dec_deg):
    """Ecliptic latitude (deg) of ICRS directions (J2000, fixed obliquity).

    Used only as an image-stratum key (see run_shadow_test.py); the
    shadow kernel itself works in mean-of-date coordinates.
    """
    ra = np.radians(np.asarray(ra_deg, dtype=float))
    dec = np.radians(np.asarray(dec_deg, dtype=float))
    eps = np.radians(23.43928)
    sinb = np.sin(dec) * np.cos(eps) - np.cos(dec) * np.sin(ra) * np.sin(eps)
    return np.degrees(np.arcsin(np.clip(sinb, -1.0, 1.0)))


def _ecl_band(abs_beta_deg):
    return np.where(abs_beta_deg < 10.0, 0, np.where(abs_beta_deg < 30.0, 1, 2)).astype(np.int8)



def compute_coverage(images: pd.DataFrame, chunk_rows: int = 20_000) -> pd.DataFrame:
    """Coverage rows for joined IRSA image rows.

    ``images`` must carry pid, obsjd, exptime, fid, maglimit and
    ra1..dec4 (one row per quadrant image). Returns one row per image
    with per-region fractions (mean of the 49 grid indicators) and the
    stratum keys used by ``shadow_stat`` (fid, magbin, gal_band, year,
    night). Rows with non-finite corners/time are dropped (counted in
    the returned frame's attrs as ``n_dropped``).
    """
    needed = ["pid", "obsjd", "exptime", "fid", "maglimit"] + [f"{c}{i}" for i in range(1, 5) for c in ("ra", "dec")]
    missing = [c for c in needed if c not in images.columns]
    if missing:
        raise ValueError(f"images missing columns: {missing}")
    df = images.copy()
    ok = np.isfinite(df[needed].to_numpy(dtype=float)).all(axis=1)
    n_dropped = int((~ok).sum())
    df = df.loc[ok].reset_index(drop=True)
    out_parts = []
    for lo in range(0, len(df), chunk_rows):
        part = df.iloc[lo : lo + chunk_rows]
        corners = np.stack(
            [_unit_from_radec(part[f"ra{i}"].to_numpy(), part[f"dec{i}"].to_numpy()) for i in range(1, 5)],
            axis=1,
        )  # (N,4,3)
        jd_mid = mid_exposure_jd(part["obsjd"].to_numpy(dtype=float), part["exptime"].to_numpy(dtype=float))
        sun_unit, dist, eps = _sun_of_date(jd_mid)
        obs = _observer_of_date(jd_mid)
        rot = _precession_matrix_j2000_to_date(jd_mid)
        grid_j2000 = _grid_units(corners)  # (N,49,3)
        grid_od = np.einsum("nij,nkj->nki", rot, grid_j2000)
        grid_od /= np.linalg.norm(grid_od, axis=-1, keepdims=True)
        cls = _classify_units(grid_od, obs[:, None, :], sun_unit[:, None, :], dist[:, None], eps[:, None])
        centre_unit = corners.mean(axis=1)
        centre_unit /= np.linalg.norm(centre_unit, axis=1, keepdims=True)
        centre_ra = np.degrees(np.arctan2(centre_unit[:, 1], centre_unit[:, 0])) % 360.0
        centre_dec = np.degrees(np.arcsin(np.clip(centre_unit[:, 2], -1.0, 1.0)))
        b_deg = galactic_lat_deg(centre_ra, centre_dec)
        year, month, day = jd_to_ymd(jd_mid)
        rec = pd.DataFrame(
            {
                "pid": part["pid"].to_numpy(),
                "nid": part["nid"].to_numpy() if "nid" in part else np.full(len(part), -1),
                "field": part["field"].to_numpy() if "field" in part else np.full(len(part), -1),
                "rcid": part["rcid"].to_numpy() if "rcid" in part else np.full(len(part), -1),
                "fid": part["fid"].to_numpy(),
                "obsjd_mid": jd_mid,
                "exptime": part["exptime"].to_numpy(dtype=float),
                "maglimit": part["maglimit"].to_numpy(dtype=float),
                "seeing": part["seeing"].to_numpy(dtype=float) if "seeing" in part else np.full(len(part), np.nan),
                "area_deg2": _quad_area_deg2(corners),
                "gal_lat_deg": b_deg,
                "gal_band": _gal_band(np.abs(b_deg)),
                "ecl_lat_deg": ecliptic_lat_deg(centre_ra, centre_dec),
                "ecl_band": _ecl_band(np.abs(ecliptic_lat_deg(centre_ra, centre_dec))),
                "magbin": (np.floor(part["maglimit"].to_numpy(dtype=float) * 2) / 2.0),
                "year": year.astype(np.int32),
                "night": (year * 10000 + month * 100 + day).astype(np.int32),
            }
        )
        for name in REGIONS:
            rec[f"frac_{name}"] = cls[name].mean(axis=1).astype(np.float32)
        out_parts.append(rec)
    if not out_parts:
        empty = pd.DataFrame(columns=["pid"])
        empty.attrs["n_dropped"] = n_dropped
        return empty
    out = pd.concat(out_parts, ignore_index=True)
    out.attrs["n_dropped"] = n_dropped
    return out


def _quad_area_deg2(corner_units):
    c1, c2, c3, c4 = (corner_units[..., i, :] for i in range(4))
    omega = np.abs(_solid_angle(c1, c2, c3)) + np.abs(_solid_angle(c1, c3, c4))
    return omega * (180.0 / np.pi) ** 2

image_area_deg2 = _quad_area_deg2


# --------------------------------------------------------------------------
# Runner: IRSA month files (filtered to alert pids) -> chunked Parquet.
# --------------------------------------------------------------------------
def _load_pid_set(data_root: Path, tuning_only: bool) -> set:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import blind  # local module; only used when tuning_only

    pids = set()
    for night_dir in sorted((data_root / "alerts").glob("*")):
        if tuning_only and not blind.is_tuning(night_dir.name):
            continue
        f = night_dir / "pids.parquet"
        if f.exists():
            import pyarrow.parquet as pq

            pids.update(pq.read_table(f, columns=["pid"]).column(0).to_pylist())
    return pids


def _chunk_worker(args):
    stem, idx, df = args
    return stem, idx, compute_coverage(df)


def run_coverage(
    data_root: Path,
    out_dir: Path,
    tuning_only: bool = False,
    workers: int = 1,
    chunk_images: int = 20_000,
    limit_images: int | None = None,
    months: list[str] | None = None,
) -> dict:
    """Process IRSA month files joined to alert pids; resumable per chunk.

    Output files ``coverage_<month>_<chunk:04d>.parquet`` in ``out_dir``;
    a chunk whose output already exists is skipped. Returns a summary
    dict (images written, dropped, seconds, images/s).
    """
    import pyarrow.parquet as pq

    data_root, out_dir = Path(data_root), Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    pid_set = _load_pid_set(data_root, tuning_only)
    pid_sorted = np.array(sorted(pid_set), dtype=np.int64)
    total = 0
    dropped = 0
    files = sorted((data_root / "irsa_meta").glob("*.parquet"))
    if months:
        files = [f for f in files if f.stem in months]
    for irsa_file in files:
        stem = irsa_file.stem
        table = pq.read_table(irsa_file)
        if table.num_rows == 0:
            continue
        frame = table.to_pandas()
        keep = np.isin(frame["pid"].to_numpy(dtype=np.int64), pid_sorted)
        frame = frame.loc[keep].reset_index(drop=True)
        if limit_images is not None:
            frame = frame.iloc[: max(limit_images - total, 0)]
        chunks = [frame.iloc[i : i + chunk_images] for i in range(0, len(frame), chunk_images)]
        jobs = [
            (stem, i, ch) for i, ch in enumerate(chunks)
            if not (out_dir / f"coverage_{stem}_{i:04d}.parquet").exists()
        ]
        if workers > 1 and len(jobs) > 1:
            import multiprocessing as mp

            with mp.get_context("fork").Pool(workers) as pool:
                results = pool.map(_chunk_worker, jobs)
        else:
            results = [_chunk_worker(j) for j in jobs]
        for s, i, rec in results:
            out_path = out_dir / f"coverage_{s}_{i:04d}.parquet"
            tmp = out_path.with_suffix(".tmp.parquet")
            rec.to_parquet(tmp, index=False)
            tmp.rename(out_path)
            total += len(rec)
            dropped += int(rec.attrs.get("n_dropped", 0))
            print(f"{out_path.name}: {len(rec)} images", flush=True)
        if limit_images is not None and total >= limit_images:
            break
    secs = time.time() - t0
    return {"images": total, "dropped": dropped, "seconds": secs,
            "images_per_s": total / secs if secs > 0 else float("inf")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data-root", default=str(Path(__file__).resolve().parent.parent / "data"))
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tuning-only", action="store_true")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--chunk-images", type=int, default=20_000)
    ap.add_argument("--limit-images", type=int, default=None)
    ap.add_argument("--months", nargs="*", default=None)
    args = ap.parse_args(argv)
    summary = run_coverage(
        Path(args.data_root), Path(args.out_dir), tuning_only=args.tuning_only,
        workers=args.workers, chunk_images=args.chunk_images,
        limit_images=args.limit_images, months=args.months,
    )
    print(summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
