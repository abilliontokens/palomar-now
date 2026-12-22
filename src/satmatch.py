"""Match ZTF flashes in one exposure to catalogued Earth-orbiting objects.

Method (preregistration.md section 6)
-------------------------------------
For one exposure [jd_start, jd_start+exptime] (UTC JD) at Palomar
(lat 33.3563 N, lon -116.8650 E, 1712 m):

1. Propagate every candidate object with sgp4's vectorised ``SatrecArray``
   at exposure start / mid / end.  SGP4 input times are UTC Julian dates,
   the same scale as the TLE epochs, so no TT-UTC correction is applied
   (it cancels in the propagation interval; verified against skyfield).
2. Convert TEME -> GCRS with a per-time rotation matrix extracted from
   astropy's TEME->GCRS transform (basis vectors; the transform is a pure
   rotation to machine precision).  GCRS Cartesian axes are ICRS-aligned
   (astropy/skyfield convention), so the resulting topocentric direction
   is in the ICRS-like catalog frame of the ZTF alert RA/Dec.  A light-time
   retardation is applied: r_ret = r - v * range/c (one iteration), which
   is the direction the photons actually arrived from.
3. Pre-select objects whose topocentric track (two great-circle segments
   start-mid, mid-end) passes within ~1 deg of a flash, then compute per
   flash-object pair the cross-track distance ``d_x`` (deg, to the
   great-circle extension of the segment) and along-track overshoot
   ``d_a`` (deg beyond the segment ends; 0 inside).  Range and altitude
   are interpolated to the closest point on the track.

The best match per flash minimises ``d_x + d_a``.  Return columns:
``norad_id, d_x_deg, d_a_deg, range_km, tle_age_days, altitude_km``.

Performance: propagation of ~30k objects x 3 times is ~20-60 ms; the
per-flash pre-selection is a few (N,3) operations.  Measured end-to-end on
the server (see docs/satmatch_calibration.md).  ``SatrecArray`` construction
from TLE lines (~0.2 s per 30k) is done once per TLE snapshot and cached by
:class:`ExposureMatcher`.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

__all__ = [
    "PALOMAR_LAT_DEG",
    "PALOMAR_LON_DEG",
    "PALOMAR_HEIGHT_M",
    "C_KM_S",
    "radec_to_unit",
    "segment_distances",
    "polyline_distances",
    "propagate_tracks",
    "match_exposure",
    "ExposureMatcher",
]

PALOMAR_LAT_DEG = 33.3563
PALOMAR_LON_DEG = -116.8650
PALOMAR_HEIGHT_M = 1712.0
C_KM_S = 299792.458
EARTH_R_KM = 6371.0

_EARTH_LOCATION = None
_FRAME_CACHE: dict[float, tuple[np.ndarray, np.ndarray]] = {}

def _earth_location():
    global _EARTH_LOCATION
    if _EARTH_LOCATION is None:
        import astropy.units as u
        from astropy.coordinates import EarthLocation

        _EARTH_LOCATION = EarthLocation(
            lat=PALOMAR_LAT_DEG * u.deg,
            lon=PALOMAR_LON_DEG * u.deg,
            height=PALOMAR_HEIGHT_M * u.m,
        )
    return _EARTH_LOCATION


def _frame_at(jd_utc: float) -> tuple[np.ndarray, np.ndarray]:
    """(TEME->GCRS rotation matrix, observer GCRS position km) at jd_utc.

    Cached per (rounded) time; exposures share at most a handful of times.
    """
    key = round(float(jd_utc), 7)
    got = _FRAME_CACHE.get(key)
    if got is not None:
        return got
    import astropy.units as u
    from astropy.coordinates import GCRS, TEME, CartesianRepresentation, SkyCoord
    from astropy.time import Time

    t = Time(float(jd_utc), format="jd", scale="utc")
    basis = np.eye(3)
    coord = SkyCoord(
        CartesianRepresentation(
            basis[:, 0] * u.km, basis[:, 1] * u.km, basis[:, 2] * u.km
        ),
        frame=TEME(obstime=t),
    )
    mat = coord.transform_to(GCRS(obstime=t)).cartesian.xyz.si.value / 1000.0
    # xyz.value is (3,3) with columns = images of the basis vectors, i.e. R itself.
    # Columns are images of basis vectors -> mat as built is already R (rows=xyz of images transposed);
    # xyz.si.value has shape (3,3): components x,y,z of the 3 basis images (columns).
    mat = np.asarray(mat, dtype=float)
    obs_gcrs = _earth_location().get_gcrs(t).cartesian.xyz.si.value.ravel() / 1000.0
    _FRAME_CACHE[key] = (mat, obs_gcrs)
    return mat, obs_gcrs


def radec_to_unit(ra_deg, dec_deg) -> np.ndarray:
    ra = np.radians(np.asarray(ra_deg, dtype=float))
    dec = np.radians(np.asarray(dec_deg, dtype=float))
    return np.stack(
        [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1
    )


def _segment_one(flash_unit, a, b):
    """Great-circle segment distances for unit flash vs unit endpoints.

    flash_unit: (F,3); a, b: (N,3).  Returns dx, da, frac, closest_unit
    each (F,N) or (...,) broadcasting as (F,N).  dx = cross-track angle to
    the great-circle extension (deg); da = overshoot beyond ends (deg,
    0 if the perpendicular projection lies within the segment).
    """
    f = flash_unit[:, None, :]  # (F,1,3)
    aa = a[None, :, :]
    bb = b[None, :, :]
    n = np.cross(aa, bb)
    nn = np.linalg.norm(n, axis=-1)  # (F,N)
    total = np.arccos(np.clip(np.einsum("fni,fni->fn", aa, bb), -1, 1))
    # tangent at a toward b
    ab = np.einsum("fnj,fnj->fn", aa, bb)[..., None]
    tang = bb - ab * aa
    tn = np.linalg.norm(tang, axis=-1, keepdims=True)
    tiny = (tn[..., 0] == 0) | (nn == 0)
    e2 = np.where(tn > 0, tang / np.where(tn > 0, tn, 1.0), 0.0)
    # along-track signed angle of the flash's projection, from a
    f_along = np.einsum("fni,fni->fn", f, e2)
    f_a = np.einsum("fni,fni->fn", f, aa)
    s_ang = np.arctan2(f_along, f_a)  # signed; ~0 at a, ~total at b for on-track
    da = np.where(s_ang < 0.0, -np.degrees(s_ang), np.where(s_ang > np.radians(0) + total, np.degrees(s_ang - total), 0.0))
    da = np.maximum(da, 0.0)
    frac = np.where(total > 0, np.clip(np.radians(np.where(s_ang < 0, 0.0, np.minimum(s_ang, total))) / np.where(total > 0, total, 1.0), 0, 1), 0.0)
    # cross-track: angle to great-circle plane through a,b
    nh = np.where(nn[..., None] > 0, n / np.where(nn[..., None] > 0, nn[..., None], 1.0), 0.0)
    sin_dx = np.einsum("fni,fni->fn", f, nh)
    dx_plane = np.degrees(np.arcsin(np.clip(np.abs(sin_dx), 0, 1)))
    # closest point on segment (for degenerate / tiny segments and reporting)
    proj = f - sin_dx[..., None] * nh
    pn = np.linalg.norm(proj, axis=-1, keepdims=True)
    proj_u = np.where(pn > 0, proj / np.where(pn > 0, pn, 1.0), aa)
    closest = np.where(
        (s_ang >= 0)[:, :, None] & (s_ang <= total)[:, :, None], proj_u, np.where((s_ang < 0)[:, :, None], aa, bb)
    )
    ang_closest = np.degrees(np.arccos(np.clip(np.einsum("fni,fni->fn", f, closest), -1, 1)))
    dx = np.where(tiny, ang_closest, dx_plane)
    # for tiny segments dx is distance to the (single) point and da=0 semantics:
    da = np.where(tiny, 0.0, da)
    # NaN inputs (SGP4 failures) must propagate as NaN, never as dx=0:
    invalid = ~(np.isfinite(aa).all(axis=-1) & np.isfinite(bb).all(axis=-1) & np.isfinite(f).all(axis=-1))
    dx = np.where(invalid, np.nan, dx)
    da = np.where(invalid, np.nan, da)
    frac = np.where(invalid, np.nan, frac)
    ang_closest = np.where(invalid, np.nan, ang_closest)
    return dx, da, frac, ang_closest


def segment_distances(flash_unit: np.ndarray, track_unit: np.ndarray):
    """dx, da, frac, ang_closest for flash(s) vs object track polyline.

    flash_unit: (F,3).  track_unit: (N,3,3) unit vectors at start/mid/end.
    Returns arrays (F,N): dx/da (deg) for the better of the two segments by
    dx+da, frac = position along the full track in [0,1] (segment-weighted),
    ang_closest = angular distance to the closest point on the polyline.
    """
    flash_unit = np.atleast_2d(np.asarray(flash_unit, dtype=float))
    d1 = _segment_one(flash_unit, track_unit[:, 0], track_unit[:, 1])
    d2 = _segment_one(flash_unit, track_unit[:, 1], track_unit[:, 2])
    dx1, da1, fr1, ac1 = d1
    dx2, da2, fr2, ac2 = d2
    s1 = np.where(np.isfinite(dx1 + da1), dx1 + da1, np.inf)
    s2 = np.where(np.isfinite(dx2 + da2), dx2 + da2, np.inf)
    use2 = s2 < s1
    dx = np.where(use2, dx2, dx1)
    da = np.where(use2, da2, da1)
    frac = np.where(use2, 0.5 + 0.5 * fr2, 0.5 * fr1)
    ang_closest = np.fmin(ac1, ac2)
    return dx, da, frac, ang_closest


@dataclass
class _Track:
    unit: np.ndarray  # (N,3times,3) topocentric unit vectors, ICRS-like
    range_km: np.ndarray  # (N,3times)
    geo_r_km: np.ndarray  # (N,3times,3) geocentric GCRS positions (retarded)


def propagate_tracks(satrec_array, norad_ids, jd_times, apply_light_time=True) -> _Track:
    """Topocentric unit vectors for all objects at each time in jd_times."""
    norad_ids = np.asarray(norad_ids)
    n = len(norad_ids)
    jd_times = np.asarray(jd_times, dtype=float)
    jd_int = np.floor(jd_times)
    fr = jd_times - jd_int
    err, r_teme, v_teme = satrec_array.sgp4(jd_int, fr)  # (N,T,3) km, km/s
    r_teme = np.asarray(r_teme, dtype=float)
    v_teme = np.asarray(v_teme, dtype=float)
    T = len(jd_times)
    unit = np.empty((n, T, 3))
    rng = np.empty((n, T))
    geo = np.empty((n, T, 3))
    bad_any = (np.asarray(err) != 0).any(axis=1)  # exclude SGP4-failed objects wholesale
    for k, jd in enumerate(jd_times):
        mat, obs_gcrs = _frame_at(float(jd))
        r = r_teme[:, k, :]
        if apply_light_time:
            obs_teme = mat.T @ obs_gcrs
            d0 = r - obs_teme[None, :]
            rng0 = np.linalg.norm(d0, axis=1)
            r = r - v_teme[:, k, :] * (rng0 / C_KM_S)[:, None]
        gcrs = r @ mat.T  # rows: R @ r  (mat columns are basis images)
        geo[:, k, :] = gcrs
        vec = gcrs - obs_gcrs[None, :]
        rng[:, k] = np.linalg.norm(vec, axis=1)
        unit[:, k, :] = vec / np.where(rng[:, k, None] > 0, rng[:, k, None], 1.0)
    unit[bad_any] = np.nan
    rng[bad_any] = np.nan
    geo[bad_any] = np.nan
    return _Track(unit=unit, range_km=rng, geo_r_km=geo)



def match_exposure(
    satrec_array,
    norad_ids,
    tle_epoch_jd,
    jd_start: float,
    exptime_s: float,
    ra_deg,
    dec_deg,
    preselect_deg: float = 1.0,
    apply_light_time: bool = True,
) -> pd.DataFrame:
    """Best catalogued match per flash in one exposure.

    Returns DataFrame with one row per flash: flash_index, norad_id
    (-1 if none within preselection), satrec_index, d_x_deg, d_a_deg,
    range_km, tle_age_days, altitude_km.
    """
    ra_deg = np.atleast_1d(np.asarray(ra_deg, dtype=float))
    dec_deg = np.atleast_1d(np.asarray(dec_deg, dtype=float))
    norad_ids = np.asarray(norad_ids)
    tle_epoch_jd = np.asarray(tle_epoch_jd, dtype=float)
    times = float(jd_start) + np.array([0.0, 0.5 * exptime_s, exptime_s]) / 86400.0
    track = propagate_tracks(satrec_array, norad_ids, times, apply_light_time=apply_light_time)
    flash_u = radec_to_unit(ra_deg, dec_deg)
    dx, da, frac, angc = segment_distances(flash_u, track.unit)
    score = dx + da
    score = np.where(np.isfinite(score) & (angc <= preselect_deg), score, np.inf)
    best = np.argmin(score, axis=1)
    rows = []
    mid_jd = float(times[1])
    for fi in range(len(ra_deg)):
        j = int(best[fi])
        if not np.isfinite(score[fi, j]):
            rows.append(
                {
                    "flash_index": fi,
                    "norad_id": -1,
                    "satrec_index": -1,
                    "d_x_deg": np.nan,
                    "d_a_deg": np.nan,
                    "range_km": np.nan,
                    "tle_age_days": np.nan,
                    "altitude_km": np.nan,
                }
            )
            continue
        fr = float(frac[fi, j]) * 2.0
        i0 = int(min(max(int(np.floor(fr)), 0), 1))
        w = min(max(fr - i0, 0.0), 1.0)
        r_geo = (1 - w) * track.geo_r_km[j, i0] + w * track.geo_r_km[j, i0 + 1]
        rng = (1 - w) * track.range_km[j, i0] + w * track.range_km[j, i0 + 1]
        rows.append(
            {
                "flash_index": fi,
                "norad_id": int(norad_ids[j]),
                "satrec_index": j,
                "d_x_deg": float(dx[fi, j]),
                "d_a_deg": float(da[fi, j]),
                "range_km": float(rng),
                "tle_age_days": float(mid_jd - tle_epoch_jd[j]),
                "altitude_km": float(np.linalg.norm(r_geo) - EARTH_R_KM),
            }
        )
    return pd.DataFrame(rows)


def object_track_distances(flash_unit, track_unit_one) -> tuple[np.ndarray, np.ndarray]:
    """(dx_deg, da_deg) per flash for a single object's track (3,3) unit vectors."""
    tu = np.asarray(track_unit_one, dtype=float)[None, :, :]
    dx, da, _, _ = segment_distances(np.atleast_2d(flash_unit), tu)
    return dx[:, 0], da[:, 0]


def polyline_distances(flash_unit: np.ndarray, track_unit: np.ndarray):
    """dx, da, frac, ang_closest per flash vs one object's K-point track polyline.

    track_unit: (K,3) unit vectors at increasing times.  Returns 1-D arrays
    (F,) choosing per flash the segment minimising dx+da; frac in [0,1] is
    the position along the polyline (segment-weighted).
    """
    fu = np.atleast_2d(np.asarray(flash_unit, dtype=float))
    track_unit = np.asarray(track_unit, dtype=float)
    K = len(track_unit)
    best_dx = np.full(len(fu), np.inf)
    best_da = np.full(len(fu), np.inf)
    best_sc = np.full(len(fu), np.inf)
    best_fr = np.zeros(len(fu))
    best_ac = np.full(len(fu), np.inf)
    for i in range(K - 1):
        dx, da, fr, angc = _segment_one(fu, track_unit[i][None, :], track_unit[i + 1][None, :])
        dx = dx[:, 0]
        da = da[:, 0]
        sc = dx + da
        m = sc < best_sc
        best_dx = np.where(m, dx, best_dx)
        best_da = np.where(m, da, best_da)
        best_sc = np.where(m, sc, best_sc)
        best_fr = np.where(m, (i + fr[:, 0]) / max(K - 1, 1), best_fr)
        best_ac = np.fmin(best_ac, angc[:, 0])
    bad = ~np.isfinite(best_sc)
    best_dx = np.where(bad, np.nan, best_dx)
    best_da = np.where(bad, np.nan, best_da)
    best_fr = np.where(bad, np.nan, best_fr)
    best_ac = np.where(bad, np.nan, best_ac)
    return best_dx, best_da, best_fr, best_ac


@dataclass
class ExposureMatcher:
    """Matcher with a cached SatrecArray for one TLE snapshot (one day)."""

    satrec_array: object
    norad_ids: np.ndarray
    tle_epoch_jd: np.ndarray
    sats: list = field(default_factory=list, repr=False)
    _track_cache: dict = field(default_factory=dict, repr=False)

    @classmethod
    def from_tle_lines(cls, norad_ids, epoch_jd, line1s, line2s) -> "ExposureMatcher":
        from sgp4.api import Satrec, SatrecArray

        sats = [Satrec.twoline2rv(l1, l2) for l1, l2 in zip(line1s, line2s)]
        return cls(
            satrec_array=SatrecArray(sats),
            norad_ids=np.asarray(norad_ids),
            tle_epoch_jd=np.asarray(epoch_jd, dtype=float),
            sats=sats,
        )

    @classmethod
    def from_store(cls, store, jd: float) -> "ExposureMatcher":
        snap = store.asof(float(jd))
        return cls.from_tle_lines(snap["norad_id"], snap["epoch_jd"], snap["line1"], snap["line2"])

    def match(self, jd_start, exptime_s, ra_deg, dec_deg, **kw) -> pd.DataFrame:
        return match_exposure(
            self.satrec_array, self.norad_ids, self.tle_epoch_jd, jd_start, exptime_s, ra_deg, dec_deg, **kw
        )

    def track_unit(self, j: int, jd_times):
        tr = propagate_tracks(self.satrec_array, self.norad_ids, jd_times)
        return tr.unit[j]

    def track_fine(self, j: int, jd_times):
        """Topocentric unit vectors (K,3) for object j at jd_times (1-object array)."""
        from sgp4.api import SatrecArray

        arr = SatrecArray([self.sats[j]])
        tr = propagate_tracks(arr, self.norad_ids[j : j + 1], np.asarray(jd_times, dtype=float))
        return tr.unit[0]
