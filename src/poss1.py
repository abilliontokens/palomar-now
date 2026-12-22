"""Q4 (preregistration section 10): the Palomar Now shadow statistic on the
POSS-I transient catalogue (VASCO-ML v2.0.0, 107,875 rows / 635 plates).

Primary expectation (preregistered): within-plate
``E = sum_p N_p f_p`` where ``N_p`` is the plate's transient count and
``f_p`` the fraction of the plate footprint inside the shadow region at
the plate's mid-exposure time.  Also reported: the area-weighted
plate-coverage expectation, Doherty's equal-plate expectation, a
2-degree centre-disc variant of both, and the hemispheric expectation,
with a plate bootstrap (resampling plates) for ``R = O/E`` and a
shuffled-plate-time null (plate times permuted among plates of the same
Sep-Aug season).

Shadow classification uses ``shadow_indep.shadow_state`` (cone umbra,
Palomar topocentric, ICRS sightlines) exactly as for ZTF.  The DFS is
the umbra at 42,164 km trimmed by 2 degrees of geocentric angle inside
the geocentric umbra edge, the same definition as
``coverage._classify_units``.

Plate metadata come from STScI DSS plate headers served by the IRSA
bulk archive (see ``docs/q4_poss1.md`` for provenance): PLATERA /
PLATEDEC (J2000 plate centre), DATE-OBS (exposure start, UTC),
EXPOSURE (exposure length in minutes for these plates), and the scan
footprint NAXIS1 x XPIXELSZ x PLTSCALE by NAXIS2 x YPIXELSZ x PLTSCALE.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import coverage as cov
import shadow_stat as ss
from shadow_indep import antisolar_point, shadow_state

__all__ = [
    "RADII_KM",
    "DFS_RADIUS_KM",
    "DFS_MARGIN_DEG",
    "REGIONS",
    "umbra_edge_deg",
    "shadow_masks",
    "doherty_masks",
    "epoch_mismatch_masks",
    "plate_grid_points",
    "plate_footprint_deg",
    "build_plate_table",
    "season_of_jd",
    "attach_plate_times",
    "plate_summaries",
    "plate_fractions",
    "expectations",
    "bootstrap_R",
    "point_R",
    "sparse_time_exchange",
    "permutation_Rs",
    "newut_comparison",
]

RADII_KM = (42164.0, 8371.0, 16371.0, 26371.0)
DFS_RADIUS_KM = 42164.0
DFS_MARGIN_DEG = 2.0
REGIONS = tuple([f"umbra_{int(r)}" for r in RADII_KM] + ["dfs_42164"])

EARTH_RADIUS_KM = 6371.0
SOLAR_RADIUS_KM = 696_000.0


def umbra_edge_deg(orbit_radius_km, sun_distance_km):
    """Geocentric half-angle (deg) of the cone-umbra edge on the orbit
    sphere; same formula as ``coverage._umbra_edge_half_angle_deg``."""
    return cov._umbra_edge_half_angle_deg(float(orbit_radius_km), np.asarray(sun_distance_km, dtype=float))


def _masks_from_result(res, orbit_radius_km):
    umbra = res.state == "umbra"
    edge = umbra_edge_deg(orbit_radius_km, res.sun_distance_km)
    dfs = umbra & (res.ang_geocentric_deg <= edge - DFS_MARGIN_DEG)
    return umbra, dfs


def shadow_masks(ra_deg, dec_deg, jd, orbit_radius_km=42164.0, geocentric=False):
    """Region membership for sightlines at one orbit radius.

    Returns dict with ``umbra_<r>`` and, at 42,164 km, ``dfs_42164``.
    Membership is computed plate-by-plate friendly: any broadcastable
    ra/dec/jd arrays work (``shadow_state`` broadcasts).
    """
    res = shadow_state(ra_deg, dec_deg, jd, orbit_radius_km=float(orbit_radius_km), geocentric=geocentric)
    umbra, dfs = _masks_from_result(res, orbit_radius_km)
    out = {f"umbra_{int(orbit_radius_km)}": umbra}
    if float(orbit_radius_km) == DFS_RADIUS_KM:
        out["dfs_42164"] = dfs
    return out


# --------------------------------------------------------------------------
# Doherty / VASCO-ML exact convention (replication target only)
# --------------------------------------------------------------------------
def _meeus_sun_ra_dec(jd):
    """Low-precision Meeus Sun position as coded in VASCO-ML's
    ``shadow_deficit_deciles.py:sun_position`` (MIT licence, dca-doherty/
    VASCO-ML commit da49108).  Vectorised; returns RA/Dec in degrees."""
    jd = np.asarray(jd, dtype=float)
    n = jd - 2451545.0
    L = (280.460 + 0.9856474 * n) % 360.0
    g = np.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = L + 1.915 * np.sin(g) + 0.020 * np.sin(2 * g)
    eps = np.radians(23.439 - 0.0000004 * n)
    lam_r = np.radians(lam)
    ra = np.degrees(np.arctan2(np.cos(eps) * np.sin(lam_r), np.cos(lam_r))) % 360.0
    dec = np.degrees(np.arcsin(np.sin(eps) * np.sin(lam_r)))
    return ra, dec


def _haversine_sep_deg(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, [ra1, dec1, ra2, dec2])
    a = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0))))


def doherty_masks(ra_deg, dec_deg, jd08, cone_deg=8.50):
    """Doherty/VASCO-ML convention exactly: geocentric anti-sun at
    08:00 UTC on the observation date (caller supplies that JD),
    Meeus low-precision Sun, haversine separation, cone < 8.50 deg.
    Catalogue RA/Dec used as-is against the epoch-of-date anti-sun."""
    ra = np.asarray(ra_deg, dtype=float)
    dec = np.asarray(dec_deg, dtype=float)
    jd08 = np.broadcast_to(np.asarray(jd08, dtype=float), ra.shape)
    sun_ra, sun_dec = _meeus_sun_ra_dec(jd08.ravel())
    as_ra = (sun_ra + 180.0) % 360.0
    as_dec = -sun_dec
    sep = _haversine_sep_deg(ra.ravel(), dec.ravel(), as_ra, as_dec)
    return {"doherty_umbra_42164": (sep < cone_deg).reshape(ra.shape)}


def epoch_mismatch_masks(ra_deg, dec_deg, jd_mid):
    """VASCO-ML epoch mismatch isolated: catalogue (J2000) RA/Dec taken
    as if they were mean-equator-of-date coordinates (no precession of
    the sightline), everything else as in ``coverage``.  This is what
    VASCO-ML's decile code effectively does (``precess_j2000`` defined
    but unused in its path)."""
    ra, dec, jd = np.broadcast_arrays(
        np.asarray(ra_deg, dtype=float), np.asarray(dec_deg, dtype=float), np.asarray(jd_mid, dtype=float)
    )
    ra, dec, jd = ra.ravel(), dec.ravel(), jd.ravel()
    cosd = np.cos(np.radians(dec))
    unit = np.column_stack([cosd * np.cos(np.radians(ra)), cosd * np.sin(np.radians(ra)), np.sin(dec)])
    sun_unit, dist, eps = cov._sun_of_date(jd)
    obs = cov._observer_of_date(jd)
    res = cov._classify_units(unit, obs, sun_unit, dist, eps)
    return {k: res[k] for k in REGIONS}


# --------------------------------------------------------------------------
# Plate geometry
# --------------------------------------------------------------------------
def _unit_from_radec(ra_deg, dec_deg):
    ra, dec = np.radians(np.asarray(ra_deg, dtype=float)), np.radians(np.asarray(dec_deg, dtype=float))
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def _radec_from_unit(unit):
    unit = np.asarray(unit, dtype=float)
    ra = np.degrees(np.arctan2(unit[..., 1], unit[..., 0])) % 360.0
    dec = np.degrees(np.arcsin(np.clip(unit[..., 2], -1.0, 1.0)))
    return ra, dec


def plate_grid_points(ra_cen, dec_cen, size_x_deg, size_y_deg, n=21):
    """Tangent-plane grid over a plate footprint.

    Returns (ra, dec, weights) for an ``n x n`` grid of cell centres in
    the tangent plane at the plate centre (no plate rotation is applied;
    DSS plate-solution rotations for POSS-I are <~0.5 deg).  ``weights``
    are the cell solid angles (deg^2) from the spherical-quadrilateral
    areas of the grid cells, so a weighted mean of a boolean mask is an
    area fraction.  With ``size_x_deg = size_y_deg = 0`` and ``n=1`` this
    is the plate centre.
    """
    u0 = _unit_from_radec(ra_cen, dec_cen)
    # East/north tangent basis at the centre.
    ra_r, dec_r = np.radians(ra_cen), np.radians(dec_cen)
    east = np.array([-np.sin(ra_r), np.cos(ra_r), 0.0])
    north = np.array([-np.sin(dec_r) * np.cos(ra_r), -np.sin(dec_r) * np.sin(ra_r), np.cos(dec_r)])
    edges_x = np.linspace(-0.5, 0.5, n + 1) * np.radians(size_x_deg)
    edges_y = np.linspace(-0.5, 0.5, n + 1) * np.radians(size_y_deg)
    # Corner units (n+1) x (n+1), gnomonic: u0 + xi*east + eta*north.
    gx, gy = np.meshgrid(edges_x, edges_y)
    units = u0[None, None, :] + gx[..., None] * east[None, None, :] + gy[..., None] * north[None, None, :]
    units = units / np.linalg.norm(units, axis=-1, keepdims=True)
    # Cell solid angles (deg^2) via spherical triangles, as in coverage.
    c00, c10 = units[:-1, :-1], units[:-1, 1:]
    c01, c11 = units[1:, :-1], units[1:, 1:]
    area = (np.abs(_solid_angle(c00, c10, c11)) + np.abs(_solid_angle(c00, c11, c01))) * (180.0 / np.pi) ** 2
    centres_x = 0.5 * (edges_x[:-1] + edges_x[1:])
    centres_y = 0.5 * (edges_y[:-1] + edges_y[1:])
    cx, cy = np.meshgrid(centres_x, centres_y)
    pts = u0[None, None, :] + cx[..., None] * east[None, None, :] + cy[..., None] * north[None, None, :]
    pts = pts / np.linalg.norm(pts, axis=-1, keepdims=True)
    ra, dec = _radec_from_unit(pts)
    return ra.ravel(), dec.ravel(), area.ravel()


def _solid_angle(a, b, c):
    # Signed solid angle of spherical triangle (rows ... x 3); mirrors coverage.
    num = np.einsum("...i,...i->...", a, np.cross(b, c))
    den = (
        1.0
        + np.einsum("...i,...i->...", a, b)
        + np.einsum("...i,...i->...", b, c)
        + np.einsum("...i,...i->...", c, a)
    )
    return 2.0 * np.arctan2(num, den)


def plate_footprint_deg(naxis1, xpixsz_um, plt_scale_arcsec_mm, naxis2=None, ypixsz_um=None):
    """Scan footprint (deg) from DSS header pixels: NAXIS x pixel size
    (micron) x plate scale (arcsec/mm) / 3600."""
    sx = float(naxis1) * float(xpixsz_um) * 1e-3 * float(plt_scale_arcsec_mm) / 3600.0
    if naxis2 is None:
        return sx, sx
    sy = float(naxis2) * float(ypixsz_um) * 1e-3 * float(plt_scale_arcsec_mm) / 3600.0
    return sx, sy


def season_of_jd(jd):
    """Sep-Aug observing season label (year of the September)."""
    from astropy.time import Time

    t = Time(np.asarray(jd, dtype=float).ravel(), format="jd", scale="utc")
    dts = t.to_datetime()
    y = np.array([d.year for d in dts])
    m = np.array([d.month for d in dts])
    return np.where(m >= 9, y, y - 1).astype(int)


# --------------------------------------------------------------------------
# Plate table
# --------------------------------------------------------------------------
def _jd_from_iso(series):
    from astropy.time import Time

    try:
        ts = pd.to_datetime(series, format="ISO8601")
    except ValueError:
        ts = pd.to_datetime(series, format="mixed")
    t = Time(ts.to_numpy(), scale="utc")
    return np.asarray(t.jd, dtype=float)


def build_plate_table(headers: pd.DataFrame, cat: pd.DataFrame) -> pd.DataFrame:
    """One row per catalogue plate (``cat.Name``), joined to DSS headers.

    ``headers`` needs REGION, PLATERA, PLATEDEC, DATE-OBS, EXPOSURE
    (minutes), NAXIS1/2, XPIXELSZ/YPIXELSZ, PLTSCALE, PLATEID, PLTLABEL.
    Plates without a header fall back to 08:00 UTC on their NEW_UT date
    (``time_source='fallback08'``) with the transients' circular-mean
    centre.  Returns the table sorted by plate name, with per-plate
    transient count ``n_transients``.
    """
    counts = cat.groupby("Name").size().rename("n_transients")
    newut = cat.groupby("Name")["NEW_UT"].agg(lambda s: s.iloc[0]).rename("new_ut")
    plates = counts.rename_axis("plate").reset_index().join(newut, on="plate")
    cen = {}
    for name, grp in cat.groupby("Name"):
        u = _unit_from_radec(grp["RA"].to_numpy(), grp["Dec"].to_numpy())
        m = u.mean(axis=0)
        cen[name] = _radec_from_unit(m / np.linalg.norm(m))
    plates["cat_ra_cen"] = plates["plate"].map(lambda p: cen[p][0])
    plates["cat_dec_cen"] = plates["plate"].map(lambda p: cen[p][1])

    h = headers.copy()
    h = h.rename(columns={"REGION": "plate"})
    plates = plates.merge(h, on="plate", how="left", suffixes=("", "_hdr"))

    has_hdr = plates["PLATERA"].notna() & plates["DATE-OBS"].notna()
    jd_start = np.full(len(plates), np.nan)
    jd_mid = np.full(len(plates), np.nan)
    exposure_min = pd.to_numeric(plates.get("EXPOSURE"), errors="coerce").to_numpy(dtype=float)
    if has_hdr.any():
        jd_start[has_hdr.to_numpy()] = _jd_from_iso(plates.loc[has_hdr, "DATE-OBS"])
        jd_mid[has_hdr.to_numpy()] = jd_start[has_hdr.to_numpy()] + exposure_min[has_hdr.to_numpy()] / 2.0 / 1440.0
    # Fallback: 08:00 UTC on the NEW_UT date for plates without headers.
    fb = ~has_hdr.to_numpy()
    if fb.any():
        nus = pd.to_datetime(plates.loc[fb, "new_ut"])
        midnight = nus.dt.normalize()
        fb_jd = _jd_from_iso(midnight.dt.strftime("%Y-%m-%d")) + 8.0 / 24.0
        jd_mid[fb] = fb_jd
        jd_start[fb] = fb_jd
    plates["jd_start"] = jd_start
    plates["jd_mid"] = jd_mid
    plates["exposure_min"] = exposure_min
    plates["time_source"] = np.where(has_hdr.to_numpy(), "header", "fallback08")
    plates["ra_cen"] = pd.to_numeric(plates["PLATERA"], errors="coerce")
    plates["dec_cen"] = pd.to_numeric(plates["PLATEDEC"], errors="coerce")
    plates.loc[fb, "ra_cen"] = plates.loc[fb, "cat_ra_cen"]
    plates.loc[fb, "dec_cen"] = plates.loc[fb, "cat_dec_cen"]
    sx = np.full(len(plates), np.nan)
    sy = np.full(len(plates), np.nan)
    if "NAXIS1" in plates.columns:
        ok = has_hdr.to_numpy() & plates["NAXIS1"].notna().to_numpy()
        for i in np.where(ok)[0]:
            sx[i], sy[i] = plate_footprint_deg(
                plates["NAXIS1"].iloc[i], plates["XPIXELSZ"].iloc[i], plates["PLTSCALE"].iloc[i],
                plates["NAXIS2"].iloc[i], plates["YPIXELSZ"].iloc[i],
            )
    # Default POSS-I scan footprint where a header lacks pixel info.
    sx = np.where(np.isnan(sx), 6.5, sx)
    sy = np.where(np.isnan(sy), 6.5, sy)
    plates["size_x_deg"] = sx
    plates["size_y_deg"] = sy
    # Footprint solid angle from the corner units.
    areas = []
    for _, r in plates.iterrows():
        _, _, w = plate_grid_points(r["ra_cen"], r["dec_cen"], r["size_x_deg"], r["size_y_deg"], n=4)
        areas.append(w.sum())
    plates["area_deg2"] = areas
    plates["season"] = season_of_jd(plates["jd_mid"].to_numpy())
    return plates.reset_index(drop=True)


def attach_plate_times(cat: pd.DataFrame, plates: pd.DataFrame, time_shift_h: float = 0.0) -> np.ndarray:
    """Mid-exposure JD per catalogue row from its plate, optionally shifted."""
    m = dict(zip(plates["plate"], plates["jd_mid"]))
    jd = cat["Name"].map(m).to_numpy(dtype=float)
    return jd + float(time_shift_h) / 24.0


def newut_comparison(plates: pd.DataFrame) -> dict:
    """What NEW_UT is, measured against the DSS headers.

    Compares NEW_UT with DATE-OBS read (a) as written HH:MM:SS start,
    (b) as written mid-exposure (start + EXPOSURE/2 min), (c) with the
    minutes field read as hundredths of an hour (start), and (d) that
    plus half the exposure.  Returns wrapped time-of-day differences
    (hours) and whole-day offsets for each hypothesis.
    """
    out = {}
    sub = plates[plates["time_source"] == "header"].copy()
    if len(sub) == 0:
        return out
    dobs = pd.to_datetime(sub["DATE-OBS"], format="mixed")
    newut = pd.to_datetime(sub["new_ut"], format="mixed")
    exp_min = pd.to_numeric(sub["exposure_min"], errors="coerce").to_numpy(dtype=float)

    def wrap_h(delta_seconds):
        return ((delta_seconds / 3600.0 + 12.0) % 24.0) - 12.0

    start_jd = _jd_from_iso(sub["DATE-OBS"])
    # Hundredths reading: HH + MM/100 + SS/10000 hours after the date midnight.
    midnight_jd = _jd_from_iso(dobs.dt.strftime("%Y-%m-%d"))
    hund_h = dobs.dt.hour.to_numpy() + dobs.dt.minute.to_numpy() / 100.0 + dobs.dt.second.to_numpy() / 10000.0
    hund_jd = midnight_jd + hund_h / 24.0
    newut_jd = _jd_from_iso(sub["new_ut"])
    hyps = {
        "start_as_written": start_jd,
        "mid_as_written": start_jd + exp_min / 2.0 / 1440.0,
        "start_hundredths": hund_jd,
        "mid_hundredths": hund_jd + exp_min / 2.0 / 1440.0,
        "end_as_written": start_jd + exp_min / 1440.0,
        "end_hundredths": hund_jd + exp_min / 1440.0,
    }
    for name, jd_h in hyps.items():
        diff_h = (newut_jd - jd_h) * 24.0
        wrapped = wrap_h(diff_h * 3600.0)
        out[name] = {
            "n": int(len(sub)),
            "wrapped_median_h": float(np.median(wrapped)),
            "wrapped_mad_h": float(np.median(np.abs(wrapped - np.median(wrapped)))),
            "frac_within_2min": float(np.mean(np.abs(wrapped) < 2.0 / 60.0)),
            "frac_within_10min": float(np.mean(np.abs(wrapped) < 10.0 / 60.0)),
            "day_offset_counts": {int(k): int(v) for k, v in zip(*np.unique(np.round(diff_h / 24.0).astype(int), return_counts=True))},
        }
    return out


# --------------------------------------------------------------------------
# Summaries, fractions, expectations
# --------------------------------------------------------------------------
def plate_summaries(cat: pd.DataFrame, plates: pd.DataFrame, masks: dict) -> pd.DataFrame:
    """Per-plate N_p and O_p for each region mask (aligned with ``cat``)."""
    out = plates[["plate", "n_transients"]].copy()
    idx = cat["Name"].map({p: i for i, p in enumerate(plates["plate"])}).to_numpy()
    idx = np.asarray(idx, dtype=int)
    for region, mask in masks.items():
        counts = np.bincount(idx[mask], minlength=len(plates))
        out[f"O_{region}"] = counts
    out["N"] = out["n_transients"].to_numpy()
    return out


def plate_fractions(plates: pd.DataFrame, radii=RADII_KM, regions=None, grid_n=21,
                    geocentric=False, time_shift_h=0.0, disc_radius_deg=None):
    """Area fraction ``f_p`` of each plate footprint inside each region.

    Grid points for all plates are classified with ``shadow_state`` at
    each plate's mid-exposure time (plus optional shift).  If
    ``disc_radius_deg`` is given, the footprint is replaced by a disc of
    that radius about the plate centre (grid over the disc's bounding
    square, points outside the disc dropped) - the Doherty centre-field
    convention.  Returns a DataFrame aligned with ``plates`` with one
    ``f_<region>`` column per region.
    """
    wanted = list(regions) if regions is not None else [f"umbra_{int(r)}" for r in radii]
    if 42164.0 in [float(r) for r in radii] and "dfs_42164" not in wanted and regions is None:
        wanted.append("dfs_42164")
    cols = {f"f_{r}": np.zeros(len(plates)) for r in wanted}
    # Build all grid points first (per plate), then classify per radius in
    # plate-sized chunks.
    grids = []
    for _, row in plates.iterrows():
        if disc_radius_deg is not None:
            ra, dec, w = plate_grid_points(row["ra_cen"], row["dec_cen"], 2 * disc_radius_deg, 2 * disc_radius_deg, n=grid_n)
            u = _unit_from_radec(ra, dec)
            u0 = _unit_from_radec(row["ra_cen"], row["dec_cen"])
            keep = np.degrees(np.arccos(np.clip(u @ u0, -1.0, 1.0))) <= disc_radius_deg
            grids.append((ra[keep], dec[keep], w[keep]))
        else:
            grids.append(plate_grid_points(row["ra_cen"], row["dec_cen"], row["size_x_deg"], row["size_y_deg"], n=grid_n))
    jd_mid = plates["jd_mid"].to_numpy(dtype=float) + float(time_shift_h) / 24.0
    by_radius = {}
    for r in radii:
        by_radius[float(r)] = {reg: np.zeros(len(plates)) for reg in wanted if reg.endswith(f"_{int(float(r))}")}
    for pi, (ra, dec, w) in enumerate(grids):
        wsum = w.sum()
        for r in radii:
            m = shadow_masks(ra, dec, jd_mid[pi], orbit_radius_km=float(r), geocentric=geocentric)
            for reg, mask in m.items():
                if reg in wanted:
                    by_radius[float(r)][reg][pi] = float(np.sum(w[mask]) / wsum) if wsum > 0 else 0.0
    out = plates[["plate"]].copy()
    for r in radii:
        for reg, vals in by_radius[float(r)].items():
            out[f"f_{reg}"] = vals
    return out


def expectations(summaries: pd.DataFrame, plate_f: pd.DataFrame, plates: pd.DataFrame,
                   region: str, all_plate_f: pd.DataFrame = None, all_plates: pd.DataFrame = None,
                   hemi_f: np.ndarray = None):
    """Expected counts under each weighting for one region.

    ``summaries`` has ``N`` and ``O_<region>`` per catalogue plate;
    ``plate_f`` has ``f_<region>`` per catalogue plate.  ``all_plate_f`` /
    ``all_plates`` optionally give fractions/areas for every POSS-I E
    plate (for the all-plate area-weighted expectation).
    """
    f = plate_f[f"f_{region}"].to_numpy(dtype=float)
    Np = summaries["N"].to_numpy(dtype=float)
    area = plates["area_deg2"].to_numpy(dtype=float)
    n_tot = Np.sum()
    out = {
        "region": region,
        "O": float(summaries[f"O_{region}"].sum()),
        "N": float(n_tot),
        "E_primary": float(np.sum(Np * f)),
        "E_area_catalogue": float(n_tot * np.sum(area * f) / np.sum(area)),
        "E_equal_catalogue": float(n_tot * f.mean()),
    }
    if all_plate_f is not None and all_plates is not None:
        fa = all_plate_f[f"f_{region}"].to_numpy(dtype=float)
        aa = all_plates["area_deg2"].to_numpy(dtype=float)
        out["E_area_allplates"] = float(n_tot * np.sum(aa * fa) / np.sum(aa))
        out["E_equal_allplates"] = float(n_tot * fa.mean())
        out["frac_area_allplates"] = float(np.sum(aa * fa) / np.sum(aa))
    if hemi_f is not None:
        out["E_hemispheric"] = float(n_tot * np.mean(np.asarray(hemi_f, dtype=float)))
        out["frac_hemispheric"] = float(np.mean(np.asarray(hemi_f, dtype=float)))
    out["frac_primary"] = out["E_primary"] / n_tot if n_tot else np.nan
    out["frac_area_catalogue"] = out["E_area_catalogue"] / n_tot if n_tot else np.nan
    out["frac_equal_catalogue"] = out["E_equal_catalogue"] / n_tot if n_tot else np.nan
    return out


def point_R(O, E):
    return float(O) / float(E) if E and E > 0 else np.nan


def bootstrap_R(summaries: pd.DataFrame, plate_f: pd.DataFrame, plates: pd.DataFrame,
                region: str, n_reps=10_000, seed=0, hemi_f=None):
    """Plate bootstrap (resample plates with replacement) 95% CI for R
    under every expectation.  E is recomputed from the resampled plates
    with the same formula as the point estimate."""
    rng = np.random.default_rng(seed)
    f = plate_f[f"f_{region}"].to_numpy(dtype=float)
    Np = summaries["N"].to_numpy(dtype=float)
    Op = summaries[f"O_{region}"].to_numpy(dtype=float)
    area = plates["area_deg2"].to_numpy(dtype=float)
    n = len(Np)
    R = {k: np.empty(n_reps) for k in ("primary", "area_catalogue", "equal_catalogue", "hemispheric")}
    hf = None if hemi_f is None else np.asarray(hemi_f, dtype=float)
    for b in range(n_reps):
        idx = rng.integers(0, n, n)
        Ob = Op[idx].sum()
        Nb = Np[idx].sum()
        fb, ab = f[idx], area[idx]
        R["primary"][b] = point_R(Ob, np.sum(Np[idx] * fb))
        R["area_catalogue"][b] = point_R(Ob, Nb * np.sum(ab * fb) / np.sum(ab))
        R["equal_catalogue"][b] = point_R(Ob, Nb * fb.mean())
        if hf is not None:
            R["hemispheric"][b] = point_R(Ob, Nb * hf[idx].mean())
    out = {}
    for k, v in R.items():
        if hf is None and k == "hemispheric":
            continue
        out[k] = {
            "R_median": float(np.nanmedian(v)),
            "ci_lo": float(np.nanpercentile(v, 2.5)),
            "ci_hi": float(np.nanpercentile(v, 97.5)),
            "frac_le_1": float(np.nanmean(v <= 1.0)),
            "frac_nan": float(np.mean(np.isnan(v))),
        }
    return out


# --------------------------------------------------------------------------
# Shuffled-plate-time null
# --------------------------------------------------------------------------
def _sep_deg(ra1, dec1, ra2, dec2):
    return _haversine_sep_deg(ra1, dec1, ra2, dec2)


def sparse_time_exchange(cat: pd.DataFrame, plates: pd.DataFrame, grid_n=15,
                         screen_deg=19.0, radii=(DFS_RADIUS_KM,)):
    """Sparse matrices for the shuffled-time null at the given radii.

    Returns ``(M, F, donor_ok)`` where ``M[region]`` is a dense
    (n_plates x n_plates) array with ``M[p, q]`` = number of plate p's
    transients inside the region at plate q's mid-exposure time, and
    ``F[region][p, q]`` = plate p's footprint area fraction inside the
    region at plate q's time.  Only same-season (p, q) pairs are filled
    (the permutation never crosses seasons); screening by geocentric
    separation between the plate centre and the anti-solar point at
    plate q's time (19 deg screen comfortably covers the 8.5 deg GEO
    umbra plus the <=8.7 deg topocentric parallax) keeps the
    ``shadow_state`` work to the candidate pairs.  ``donor_ok[p, q]``
    marks same-season pairs.
    """
    p_idx = {p: i for i, p in enumerate(plates["plate"])}
    n = len(plates)
    jd_mid = plates["jd_mid"].to_numpy(dtype=float)
    as_ra, as_dec = antisolar_point(jd_mid)
    sep_cen = _sep_deg(plates["ra_cen"].to_numpy()[:, None], plates["dec_cen"].to_numpy()[:, None],
                       as_ra[None, :], as_dec[None, :])
    season = plates["season"].to_numpy()
    donor_ok = season[:, None] == season[None, :]
    halfdiag = 0.5 * np.hypot(plates["size_x_deg"].to_numpy(), plates["size_y_deg"].to_numpy())
    cand = donor_ok & (sep_cen < screen_deg + halfdiag[:, None])

    grids = []
    for _, row in plates.iterrows():
        grids.append(plate_grid_points(row["ra_cen"], row["dec_cen"], row["size_x_deg"], row["size_y_deg"], n=grid_n))
    cat_plate_idx = cat["Name"].map(p_idx).to_numpy(dtype=int)
    ra_cat = cat["RA"].to_numpy(dtype=float)
    dec_cat = cat["Dec"].to_numpy(dtype=float)

    M = {}
    F = {}
    for r in radii:
        reg_names = [f"umbra_{int(float(r))}"] + (["dfs_42164"] if float(r) == DFS_RADIUS_KM else [])
        m_mat = {reg: np.zeros((n, n)) for reg in reg_names}
        f_mat = {reg: np.zeros((n, n)) for reg in reg_names}
        for q in range(n):
            ps = np.where(cand[:, q])[0]
            if len(ps) == 0:
                continue
            for p in ps:
                rows = np.where(cat_plate_idx == p)[0]
                if len(rows):
                    m = shadow_masks(ra_cat[rows], dec_cat[rows], jd_mid[q], orbit_radius_km=float(r))
                    for reg in reg_names:
                        m_mat[reg][p, q] = float(m[reg].sum())
                gra, gdec, gw = grids[p]
                m = shadow_masks(gra, gdec, jd_mid[q], orbit_radius_km=float(r))
                for reg in reg_names:
                    f_mat[reg][p, q] = float(np.sum(gw[m[reg]]) / gw.sum())
        M.update({f"M_{reg}": m_mat[reg] for reg in reg_names})
        F.update({f"F_{reg}": f_mat[reg] for reg in reg_names})
    return M, F, donor_ok


def permutation_Rs(M: np.ndarray, F: np.ndarray, Np: np.ndarray, seasons: np.ndarray,
                   n_perm=10_000, seed=0):
    """R under each shuffled-time permutation: plate times are permuted
   _among plates of the same season (donor assignment is a within-season
    permutation); O and the primary E are recomputed with the donor
    times.  Returns the array of R values."""
    rng = np.random.default_rng(seed)
    Np = np.asarray(Np, dtype=float)
    n = len(Np)
    ar = np.arange(n)
    groups = [np.where(np.asarray(seasons) == s)[0] for s in np.unique(seasons)]
    out = np.empty(n_perm)
    for b in range(n_perm):
        donor = ar.copy()
        for g in groups:
            donor[g] = rng.permutation(g)
        O = M[ar, donor].sum()
        E = float(np.sum(Np * F[ar, donor]))
        out[b] = point_R(O, E)
    return out
