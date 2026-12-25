"""Main shadow statistic (preregistration.md section 7) and sensitivity variants.

For a group of flashes and a shadow region::

    O = flashes inside the region (own sightline and mid-exposure time)
    E = sum_s rho_s * A_s^region
    R = O / E

with strata ``s`` = filter x 0.5-mag ``maglimit`` bin x Galactic-latitude
band (|b| < 15, 15-30, > 30 deg of the image centre) x year. ``rho_s`` is
the group's flashes per unit image area in stratum ``s`` over all images
in the stratum; ``A_s^region`` is the summed image area inside the region
(``coverage.compute_coverage`` fractions x spherical quadrant areas).
A flash inherits its stratum and night from its image (``pid`` join), so
numerator and denominator strata always agree.

Uncertainty: night bootstrap -- nights resampled with replacement
(10,000 reps by default), ``O`` and ``E`` recomputed per rep from
per-night sufficient statistics (per night x stratum: flash counts
in/out and area in/out). Percentile 95% CI; two-sided bootstrap p-value
for R = 1, ``p = 2 * min(P(R_b < 1), P(R_b > 1))`` (capped at 1).
Significant at ``p < 0.0027`` per the preregistration.

Sensitivity variants (no claims attached, preregistration section 7):
area-only (single stratum), depth-weighted (image areas weighted by
``10^(0.6 * maglimit)`` within strata), and hemispheric (expected count
= total flashes x mean over exposures of the fraction of the visible
hemisphere inside the region, the 1950s-style expectation).
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

import coverage as cov

__all__ = [
    "attach_flash_strata",
    "bootstrap_from_stats",
    "bootstrap_quotient_from_stats",
    "build_sufficient_stats",
    "calibrated_significance",
    "flash_membership",
    "hemispheric_fractions",
    "hemispheric_ratio",
    "point_R",
    "ratio_estimate",
    "within_night_ratio",
]

STRATUM_COLS = ("fid", "magbin", "gal_band", "year")


def flash_membership(flashes: pd.DataFrame, regions=None) -> dict:
    """Region membership for flashes at their own sightline/time.

    Needs ra, dec and either ``jd_mid`` or ``jd`` + ``exptime`` (jd is
    exposure start). Uses the same kernel as image coverage, so flash
    and image region definitions cannot drift apart.
    """
    if "jd_mid" in flashes.columns:
        jd_mid = flashes["jd_mid"].to_numpy(dtype=float)
    else:
        jd_mid = cov.mid_exposure_jd(
            flashes["jd"].to_numpy(dtype=float),
            flashes["exptime"].to_numpy(dtype=float) if "exptime" in flashes.columns else 30.0,
        )
    res = cov.classify_sightlines(
        flashes["ra"].to_numpy(dtype=float), flashes["dec"].to_numpy(dtype=float), jd_mid
    )
    wanted = regions or cov.REGIONS
    return {r: res[r] for r in wanted}


def attach_flash_strata(flashes: pd.DataFrame, images_cov: pd.DataFrame, region: str, stratum_cols=STRATUM_COLS) -> pd.DataFrame:
    """Join flashes to their image stratum/night by pid and add ``in_region``.

    Membership is taken from column ``in_<region>`` if present, else
    computed from ra/dec/jd. Flashes whose pid has no coverage row are
    dropped (counted in attrs ``n_dropped_no_image``).
    """
    cols = ["pid", "night", *stratum_cols] + (["maglimit"] if "maglimit" in images_cov else [])
    img = images_cov.loc[images_cov["pid"].isin(flashes["pid"]), cols].drop_duplicates("pid")
    out = flashes.merge(img, on="pid", how="inner", suffixes=("", "_img"))
    n_dropped = int(len(flashes) - len(out))
    col = f"in_{region}"
    if col not in out.columns:
        if not {"ra", "dec"} <= set(out.columns):
            raise ValueError(f"flashes need {col} or ra/dec/jd to test region {region}")
        out[col] = flash_membership(out, [region])[region]
    out.attrs["n_dropped_no_image"] = n_dropped
    return out


def _encode_strata(frame: pd.DataFrame, cols, uniques=None):
    """Mixed-radix integer key per row for ``cols`` (numeric columns).

    Returns (combined_key, uniques) where uniques is the per-column
    sorted unique values (computed when not supplied). Values not in
    ``uniques`` get key -1.
    """
    if uniques is None:
        uniques = [np.unique(frame[c].to_numpy()) for c in cols]
    codes = []
    valid = np.ones(len(frame), dtype=bool)
    dims = []
    for vals_u, c in zip(uniques, cols):
        vals = frame[c].to_numpy()
        code = np.searchsorted(vals_u, vals)
        code_clip = np.clip(code, 0, len(vals_u) - 1)
        valid &= (code < len(vals_u)) & (vals_u[code_clip] == vals)
        codes.append(code_clip)
        dims.append(len(vals_u))
    combined = np.ravel_multi_index(codes, dims).astype(np.int64) if codes else np.zeros(len(frame), dtype=np.int64)
    combined = np.where(valid, combined, -1)
    return combined, uniques


def _stratum_codes(frame: pd.DataFrame, stratify: bool, stratum_cols=STRATUM_COLS):
    if not stratify:
        return np.zeros(len(frame), dtype=np.int64), [("all",)]
    combined, uniques = _encode_strata(frame, list(stratum_cols))
    uniq_combined, codes = np.unique(combined, return_inverse=True)
    keys = []
    for key in uniq_combined:
        idx = np.unravel_index(int(key), [len(u) for u in uniques])
        keys.append(tuple(u[i] for u, i in zip(uniques, idx)))
    return codes.astype(np.int64), keys


def build_sufficient_stats(
    images_cov: pd.DataFrame,
    flashes_prepared: pd.DataFrame,
    region: str,
    stratify: bool = True,
    depth_weighted: bool = False,
    image_weight: np.ndarray | None = None,
    region_frac: np.ndarray | None = None,
    flash_weight: np.ndarray | None = None,
    stratum_cols=STRATUM_COLS,
) -> dict:
    """Per-night x stratum sufficient statistics for O, E and the bootstrap.

    ``flashes_prepared`` must carry night, stratum cols and ``in_<region>``.
    Image weights default to area (x depth weight if requested);
    ``region_frac`` overrides the coverage fraction column (used for the
    hemispheric variant, where the "area" is 1 per exposure and the
    region fraction is the hemisphere fraction).
    """
    frac_col = f"frac_{region}"
    if region_frac is None:
        region_frac = images_cov[frac_col].to_numpy(dtype=float)
    if image_weight is None:
        w = images_cov["area_deg2"].to_numpy(dtype=float)
        if depth_weighted:
            w = w * 10.0 ** (0.6 * images_cov["maglimit"].to_numpy(dtype=float))
    else:
        w = np.asarray(image_weight, dtype=float)
    region_area = w * np.asarray(region_frac, dtype=float)

    img_codes, stratum_keys = _stratum_codes(images_cov, stratify, stratum_cols)
    # Flash stratum codes must use the same key ordering.
    if stratify:
        img_combined, uniques = _encode_strata(images_cov, list(stratum_cols))
        fl_combined, _ = _encode_strata(flashes_prepared, list(stratum_cols), uniques=uniques)
        uniq_combined = np.unique(img_combined)
        pos = np.searchsorted(uniq_combined, fl_combined)
        fl_codes = np.full(len(flashes_prepared), -1, dtype=np.int64)
        ok = (fl_combined >= 0) & (pos < len(uniq_combined))
        match = np.zeros(len(flashes_prepared), dtype=bool)
        match[ok] = uniq_combined[pos[ok]] == fl_combined[ok]
        fl_codes[match] = pos[match]
    else:
        fl_codes = np.zeros(len(flashes_prepared), dtype=np.int64)

    nights = np.union1d(images_cov["night"].unique(), flashes_prepared["night"].unique())
    n_strata = len(stratum_keys)
    shape = (len(nights), n_strata)
    A = np.zeros(shape)
    AR = np.zeros(shape)
    img_night_idx = np.searchsorted(nights, images_cov["night"].to_numpy()).astype(np.int64)
    np.add.at(A, (img_night_idx, img_codes), w)
    np.add.at(AR, (img_night_idx, img_codes), region_area)

    N = np.zeros(shape)
    O = np.zeros(shape)
    if len(flashes_prepared):
        fl_night_idx = np.searchsorted(nights, flashes_prepared["night"].to_numpy()).astype(np.int64)
        valid = fl_codes >= 0
        if flash_weight is None:
            fw = np.ones(len(flashes_prepared))
        else:
            fw = np.asarray(flash_weight, dtype=float)
        np.add.at(N, (fl_night_idx[valid], fl_codes[valid]), fw[valid])
        in_region = flashes_prepared[f"in_{region}"].to_numpy(dtype=bool)
        np.add.at(O, (fl_night_idx[valid & in_region], fl_codes[valid & in_region]), fw[valid & in_region])
    return {
        "nights": nights,
        "stratum_keys": stratum_keys,
        "A": A,
        "AR": AR,
        "N": N,
        "O": O,
        "region": region,
    }


def point_R(stats: dict):
    """(R, O, E) point estimate from sufficient statistics."""
    a_tot = stats["A"].sum(axis=0)
    ar_tot = stats["AR"].sum(axis=0)
    n_tot = stats["N"].sum(axis=0)
    o_tot = float(stats["O"].sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = np.where(a_tot > 0, n_tot / np.where(a_tot > 0, a_tot, 1.0), 0.0)
    e_tot = float(np.sum(rho * ar_tot))
    r = o_tot / e_tot if e_tot > 0 else float("nan")
    return r, o_tot, e_tot


def bootstrap_from_stats(stats: dict, n_reps: int = 10_000, seed: int = 0, chunk_reps: int = 1000):
    """Night-bootstrap distribution of R from sufficient statistics.

    Resamples nights with replacement; per-rep stratum totals are
    matrix products of night multiplicities with the (night x stratum)
    statistics, chunked over reps to bound memory.
    """
    rng = np.random.default_rng(seed)
    n_nights = len(stats["nights"])
    A, AR, N, O = stats["A"], stats["AR"], stats["N"], stats["O"]
    o_vec = O.sum(axis=1)
    reps = np.full(n_reps, np.nan)
    done = 0
    while done < n_reps:
        m = min(chunk_reps, n_reps - done)
        mult = rng.multinomial(n_nights, np.full(n_nights, 1.0 / n_nights), size=m).astype(float)
        a_s = mult @ A
        ar_s = mult @ AR
        n_s = mult @ N
        o_s = mult @ o_vec
        with np.errstate(divide="ignore", invalid="ignore"):
            rho = np.where(a_s > 0, n_s / np.where(a_s > 0, a_s, 1.0), 0.0)
        e_s = np.sum(rho * ar_s, axis=1)
        reps[done : done + m] = np.where(e_s > 0, o_s / np.where(e_s > 0, e_s, 1.0), np.nan)
        done += m
    r_point, o_tot, e_tot = point_R(stats)
    finite = reps[np.isfinite(reps)]
    if finite.size == 0:
        return {"R": r_point, "O": o_tot, "E": e_tot, "ci_lo": np.nan, "ci_hi": np.nan,
                "p_two_sided": np.nan, "reps": reps}
    p = 2.0 * min(float(np.mean(finite < 1.0)), float(np.mean(finite > 1.0)))
    return {
        "R": r_point,
        "O": o_tot,
        "E": e_tot,
        "ci_lo": float(np.percentile(finite, 2.5)),
        "ci_hi": float(np.percentile(finite, 97.5)),
        "p_two_sided": float(min(p, 1.0)),
        "reps": reps,
    }

def bootstrap_quotient_from_stats(stats_num: dict, stats_den: dict, n_reps: int = 10_000,
                                  seed: int = 0, chunk_reps: int = 1000):
    """Joint night-bootstrap distribution of D = R_num / R_den.

    Both stats must share nights and stratum keys (same images_cov and
    stratum_cols). The *same* night multiplicities are applied to both
    numerator and denominator stats per rep, so shared night-level
    fluctuations (pointing, weather) cancel in the quotient.
    """
    if not (np.array_equal(stats_num["nights"], stats_den["nights"])
            and stats_num["stratum_keys"] == stats_den["stratum_keys"]):
        raise ValueError("quotient stats must share nights and stratum keys")
    rng = np.random.default_rng(seed)
    n_nights = len(stats_num["nights"])
    A, AR = stats_num["A"], stats_num["AR"]
    N1, O1 = stats_num["N"], stats_num["O"].sum(axis=1)
    N2, O2 = stats_den["N"], stats_den["O"].sum(axis=1)
    reps = np.full(n_reps, np.nan)
    done = 0
    while done < n_reps:
        m = min(chunk_reps, n_reps - done)
        mult = rng.multinomial(n_nights, np.full(n_nights, 1.0 / n_nights), size=m).astype(float)
        a_s = mult @ A
        ar_s = mult @ AR
        with np.errstate(divide="ignore", invalid="ignore"):
            rho1 = np.where(a_s > 0, (mult @ N1) / np.where(a_s > 0, a_s, 1.0), 0.0)
            rho2 = np.where(a_s > 0, (mult @ N2) / np.where(a_s > 0, a_s, 1.0), 0.0)
        e1 = np.sum(rho1 * ar_s, axis=1)
        e2 = np.sum(rho2 * ar_s, axis=1)
        r1 = np.where(e1 > 0, (mult @ O1) / np.where(e1 > 0, e1, 1.0), np.nan)
        r2 = np.where(e2 > 0, (mult @ O2) / np.where(e2 > 0, e2, 1.0), np.nan)
        reps[done:done + m] = r1 / r2
        done += m
    r1p, o1, e1p = point_R(stats_num)
    r2p, o2, e2p = point_R(stats_den)
    d_point = r1p / r2p if r2p and np.isfinite(r1p / r2p) else float("nan")
    finite = reps[np.isfinite(reps)]
    if finite.size == 0:
        return {"D": d_point, "R_num": r1p, "R_den": r2p, "O_num": o1, "E_num": e1p,
                "O_den": o2, "E_den": e2p, "ci_lo": np.nan, "ci_hi": np.nan,
                "p_two_sided": np.nan, "reps": reps}
    p = 2.0 * min(float(np.mean(finite < 1.0)), float(np.mean(finite > 1.0)))
    return {"D": float(d_point), "R_num": float(r1p), "R_den": float(r2p),
            "O_num": float(o1), "E_num": float(e1p), "O_den": float(o2), "E_den": float(e2p),
            "ci_lo": float(np.percentile(finite, 2.5)),
            "ci_hi": float(np.percentile(finite, 97.5)),
            "p_two_sided": float(min(p, 1.0)), "reps": reps}


def within_night_ratio(images_cov: pd.DataFrame, flashes_prepared: pd.DataFrame, region: str,
                       stratum_cols=STRATUM_COLS, n_reps: int = 10_000, seed: int = 0,
                       chunk_reps: int = 500) -> dict:
    """Conditional R = sum_n O_n / sum_n E_n with night added to the strata.

    E_n uses flash densities from night n's own images in each stratum, so
    night-to-night rate changes cannot move R. Equivalent to
    ``build_sufficient_stats`` with ``"night"`` in ``stratum_cols``, but
    memory scales with images, not nights x strata. The interval is a
    night bootstrap of the (O_n, E_n) pairs.
    """
    keys = list(stratum_cols) + ["night"]
    img = images_cov[keys].copy()
    img["a"] = images_cov["area_deg2"].to_numpy(dtype=float)
    img["ar"] = img["a"] * images_cov[f"frac_{region}"].to_numpy(dtype=float)
    strata = img.groupby(keys, sort=False)[["a", "ar"]].sum()
    counts = flashes_prepared.groupby(keys, sort=False)[f"in_{region}"].agg(["size", "sum"])
    strata = strata.join(counts).fillna({"size": 0, "sum": 0})
    strata["e"] = np.where(strata["a"] > 0, strata["size"] / strata["a"] * strata["ar"], 0.0)
    per_night = strata.groupby(level="night")[["sum", "e"]].sum()
    o = per_night["sum"].to_numpy(dtype=float)
    e = per_night["e"].to_numpy(dtype=float)
    o_tot, e_tot = float(o.sum()), float(e.sum())
    rng = np.random.default_rng(seed)
    n = len(o)
    reps = []
    for lo in range(0, n_reps, chunk_reps):
        idx = rng.integers(0, n, size=(min(chunk_reps, n_reps - lo), n))
        with np.errstate(divide="ignore", invalid="ignore"):
            reps.append(o[idx].sum(axis=1) / e[idx].sum(axis=1))
    reps = np.concatenate(reps)
    finite = reps[np.isfinite(reps)]
    res = {"R": o_tot / e_tot if e_tot > 0 else float("nan"), "O": o_tot, "E": e_tot,
           "ci_lo": np.nan, "ci_hi": np.nan, "p_two_sided": np.nan, "boot_var": np.nan,
           "n_nights": n, "n_strata": int(len(strata))}
    if finite.size:
        res["ci_lo"] = float(np.percentile(finite, 2.5))
        res["ci_hi"] = float(np.percentile(finite, 97.5))
        res["p_two_sided"] = float(min(1.0, 2.0 * min(np.mean(finite < 1.0), np.mean(finite > 1.0))))
        res["boot_var"] = float(np.var(finite, ddof=1)) if finite.size > 1 else np.nan
    return res


def calibrated_significance(R: float, boot_var: float, placebo_R, placebo_var) -> dict:
    """Primary significance with an empirical systematic term.

    ``sigma_sys^2 = max(0, var(R_placebo) - mean(boot_var_placebo))`` over
    the placebo regions (sample variance, ddof=1): the scatter between
    same-size control regions that the night bootstrap does not explain.

    Two tests (preregistration Amendment 2 requires both to pass):
    - against 1: ``z = (R - 1) / sqrt(boot_var + sigma_sys^2)``;
    - against the placebos: ``z_centred = (R - mean(R_placebo)) /
      sqrt(boot_var + sigma_sys^2 + var_mean)``, where ``var_mean`` is the
      variance of the placebo mean, ``var(R_placebo, ddof=1) / n``.
    Two-sided Gaussian p for each. Placebos with non-finite R or variance are dropped.
    """
    pr = np.asarray(placebo_R, dtype=float)
    pv = np.asarray(placebo_var, dtype=float)
    ok = np.isfinite(pr) & np.isfinite(pv)
    n = int(ok.sum())
    if n < 2:
        raise ValueError(f"need >=2 finite placebos, got {n}")
    placebo_var_between = float(np.var(pr[ok], ddof=1))
    sys_var = max(0.0, placebo_var_between - float(np.mean(pv[ok])))
    total = float(boot_var) + sys_var
    placebo_mean = float(np.mean(pr[ok]))
    total_c = total + placebo_var_between / n

    def _z_p(delta, var):
        z = delta / math.sqrt(var) if var > 0 else float("nan")
        return z, (math.erfc(abs(z) / math.sqrt(2.0)) if math.isfinite(z) else float("nan"))

    z, p = _z_p(float(R) - 1.0, total)
    zc, pc = _z_p(float(R) - placebo_mean, total_c)
    return {"sigma_sys": math.sqrt(sys_var), "z_calibrated": z, "p_calibrated": p,
            "placebo_mean": placebo_mean, "z_centred": zc, "p_centred": pc, "n_placebos": n}



def ratio_estimate(
    images_cov: pd.DataFrame,
    flashes: pd.DataFrame,
    region: str = "umbra_42164",
    stratify: bool = True,
    depth_weighted: bool = False,
    n_boot: int = 10_000,
    seed: int = 0,
    stratum_cols=STRATUM_COLS,
) -> dict:
    """Full R estimate with night-bootstrap CI for one flash group/region."""
    prepared = attach_flash_strata(flashes, images_cov, region, stratum_cols=stratum_cols)
    stats = build_sufficient_stats(images_cov, prepared, region, stratify=stratify, depth_weighted=depth_weighted, stratum_cols=stratum_cols)
    res = bootstrap_from_stats(stats, n_reps=n_boot, seed=seed)
    res.update(
        {
            "region": region,
            "n_flashes_used": int(len(prepared)),
            "n_flashes_dropped_no_image": int(prepared.attrs.get("n_dropped_no_image", 0)),
            "n_nights": int(len(stats["nights"])),
            "n_strata": int(len(stats["stratum_keys"])),
            "significant_00027": bool(np.isfinite(res["p_two_sided"]) and res["p_two_sided"] < 0.0027),
        }
    )
    return res


def _fibonacci_hemisphere(n_samples: int) -> np.ndarray:
    """Deterministic equal-area sample directions on the unit hemisphere
    (z >= 0), horizon coordinates (east, north, up)."""
    i = (np.arange(n_samples) + 0.5) / n_samples
    z = i
    r = np.sqrt(np.maximum(0.0, 1.0 - z**2))
    az = i * n_samples * 2.399963229728653  # golden angle spiral
    return np.column_stack([r * np.sin(az), r * np.cos(az), z])


def hemispheric_fractions(jd_mid, region: str = "umbra_42164", n_samples: int = 512, chunk_images: int = 500):
    """Per-exposure fraction of the visible hemisphere inside ``region``.

    The visible hemisphere is the set of topocentric directions above
    the horizon at Palomar at mid-exposure. ``n_samples`` deterministic
    Fibonacci directions on that hemisphere are classified with the same
    kernel as everything else (one evaluation per exposure; this variant
    is a sensitivity analysis, not the main statistic).
    """
    jd_mid = np.asarray(jd_mid, dtype=float).ravel()
    template = _fibonacci_hemisphere(n_samples)
    out = np.empty(len(jd_mid))
    for lo in range(0, len(jd_mid), chunk_images):
        jd = jd_mid[lo : lo + chunk_images]
        sun_unit, dist, eps = cov._sun_of_date(jd)
        obs = cov._observer_of_date(jd)
        up = obs / np.linalg.norm(obs, axis=1, keepdims=True)
        east = np.column_stack([-up[:, 1], up[:, 0], np.zeros(len(jd))])
        east /= np.linalg.norm(east, axis=1, keepdims=True)
        north = np.cross(up, east)
        dirs = (
            template[None, :, 0:1] * east[:, None, :]
            + template[None, :, 1:2] * north[:, None, :]
            + template[None, :, 2:3] * up[:, None, :]
        )
        dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
        cls = cov._classify_units(dirs, obs[:, None, :], sun_unit[:, None, :], dist[:, None], eps[:, None])
        out[lo : lo + len(jd)] = cls[region].mean(axis=1)
    return out


def hemispheric_ratio(
    images_cov: pd.DataFrame,
    flashes: pd.DataFrame,
    region: str = "umbra_42164",
    n_boot: int = 10_000,
    seed: int = 0,
    n_samples: int = 512,
) -> dict:
    """1950s-style hemispheric expectation: E = N * mean_i(f_i^hemi)."""
    prepared = attach_flash_strata(flashes, images_cov, region)
    hemi = hemispheric_fractions(images_cov["obsjd_mid"].to_numpy(dtype=float), region, n_samples=n_samples)
    stats = build_sufficient_stats(
        images_cov,
        prepared,
        region,
        stratify=False,
        image_weight=np.ones(len(images_cov)),
        region_frac=hemi,
    )
    res = bootstrap_from_stats(stats, n_reps=n_boot, seed=seed)
    res.update(
        {
            "region": region,
            "variant": "hemispheric",
            "n_flashes_used": int(len(prepared)),
            "n_nights": int(len(stats["nights"])),
        }
    )
    return res
