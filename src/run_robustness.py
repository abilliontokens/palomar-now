"""Robustness checks of the frozen primary statistic (plan Phase 10).

Reruns the primary test of preregistration Amendment 2 (section D): the
``unexplained_now`` one-off flashes in g and r, umbra at 42,164 km, the
within-night ``eclnight`` estimator, calibrated on the twelve rotated placebo
regions (``shadow_stat.calibrated_significance``) -- under the variations of
docs/plan.md Phase 10, one table row per variation:

* thresholds, one at a time: C3 drb 0.4 / 0.6, C5 window 0.7-1.5 / 0.5-1.7,
  C2 radius 1.0" / 2.0", satellite d_x x0.5 / x2, asteroid radius 5" / 20",
  no C7;
* splits: odd / even nights, first / second half of the survey, each year,
  leave-one-year-out;
* sample: Galactic plane dropped (|b| > 20 deg only), truncated nights included;
* estimator: area-only (pooled and within-night), depth-weighted, hemispheric;
* the reverse test: each of the twelve placebo regions treated as the
  "shadow" and calibrated against the other eleven.

Nothing is relabelled and no coverage is recomputed.  Cuts are re-evaluated per
night from ``oneoff.parquet`` (the only way to move a cut); the existing
``results/satlabels`` / ``results/astlabels`` files supply the labels, and the
cached image coverage the areas.  A variant that needs a label that was never
computed (e.g. flashes admitted by a *looser* cut, satellite d_x x2) is written
as ``status=not_run`` with the reason -- never approximated.  See
docs/robustness_method.md for every variant and how it is computed.

Blind rule: main-sample nights are refused unless ``--open-main`` is given
(``run_shadow_test.select_primary_nights``).  Run on tuning nights first.

Usage (server, 8G scope)::

    src/jobs.sh run robust 8G -- "nice -n 15 ionice -c3 .venv/bin/python src/run_robustness.py \\
        --root . --tag tuning --coverage-cache results/coverage_tuning_cal.parquet"

Output: ``results/robustness_<tag>.csv`` (the table),
``results/robustness_<tag>_cutvariants.csv`` (per-cut-variant survivor and
label-coverage counts) and ``results/robustness_<tag>_summary.json``
(runtime, memory, self-checks).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

import blind  # noqa: E402
import coverage as cov  # noqa: E402
import cuts  # noqa: E402
import run_satlabel  # noqa: E402
import run_shadow_test as rst  # noqa: E402
import shadow_stat as ss  # noqa: E402

FIDS = rst.BANDS[rst.PRIMARY_BAND]  # g, r
KIND = "umbra"
OFFSETS = (0.0, *cov.PLACEBO_SHIFTS_DEG)  # real region first, then the twelve placebos
REGION_NAMES = [f"{KIND}_42164" if o == 0 else f"placebo_{cov.placebo_tag(o)}_{KIND}_42164" for o in OFFSETS]
assert REGION_NAMES[0] == rst.PRIMARY_REGION
CAL_SEED_OFFSET = 555000  # run_shadow_test.main seeds calibration_rows with seed + 555000
GAL_PLANE_DEG = 20.0
IMAGE_COLS = ["pid", "night", "year", "fid", "magbin", "gal_band", "ecl_band", "area_deg2",
              "gal_lat_deg", "obsjd_mid", "maglimit"]
AGG_KEYS = ["trunc", "gal20", "night", "year", "fid", "magbin", "gal_band", "ecl_band"]
SAT_COLS = ["candid", "satellite_match", "sat_class", "d_x_arcsec"]
AST_COLS = ["candid", "asteroid_now", "ast_offset_arcsec"]
ROW_COLS = ["variant", "family", "status", "note", "n_nights", "n_flashes", "O", "E", "R", "ci_lo", "ci_hi",
            "boot_sd", "sigma_sys", "z_calibrated", "p_calibrated", "placebo_mean", "z_centred",
            "p_centred", "n_placebos", "p_bootstrap", "seconds", "description"]
_T0 = cuts.Thresholds()
NAN = float("nan")


# ---------------------------------------------------------------------------
# Variant definitions
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class CutSpec:
    """One setting of the cuts C1-C7 (everything else as frozen)."""
    name: str
    drb_min: float = _T0.drb_min
    fwhm_lo: float = _T0.fwhm_lo
    fwhm_hi: float = _T0.fwhm_hi
    c2_radius: float = 1.5
    c7: bool = True
    loosens: bool = False  # survivors are a superset of the frozen ones


CUT_SPECS = [
    CutSpec("base"),
    CutSpec("c3_drb0.4", drb_min=0.4, loosens=True),
    CutSpec("c3_drb0.6", drb_min=0.6),
    CutSpec("c5_0.7-1.5", fwhm_lo=0.7, fwhm_hi=1.5),
    CutSpec("c5_0.5-1.7", fwhm_lo=0.5, fwhm_hi=1.7, loosens=True),
    CutSpec("c2_r1.0", c2_radius=1.0, loosens=True),
    CutSpec("c2_r2.0", c2_radius=2.0),
    CutSpec("noC7", c7=False, loosens=True),
]
SPEC = {s.name: s for s in CUT_SPECS}


@dataclass(frozen=True)
class Variant:
    name: str
    family: str
    description: str
    cut: str = "base"
    ast_r: float = 10.0  # asteroid label radius, arcsec (frozen 10)
    sat_scale: float = 1.0  # multiplier on the satellite d_x thresholds
    subset: str = "all"  # "all", "gal20" or a night/year key of night_year_predicate
    estimator: str = "eclnight"
    trunc: bool = False  # include truncated nights
    unavailable: str = ""  # reason it can never be computed from stored labels


def build_variants(years: list[int]) -> list[Variant]:
    v = [Variant("baseline", "baseline", "frozen primary: unexplained_now g+r, umbra 42,164 km, eclnight")]
    v += [
        Variant("C3_drb0.4", "threshold", "C3 drb >= 0.4 (rb threshold unchanged)", cut="c3_drb0.4"),
        Variant("C3_drb0.6", "threshold", "C3 drb >= 0.6 (rb threshold unchanged)", cut="c3_drb0.6"),
        Variant("C5_0.5-1.7", "threshold", "C5 0.5 <= fwhm/seeing_px <= 1.7", cut="c5_0.5-1.7"),
        Variant("C5_0.7-1.5", "threshold", "C5 0.7 <= fwhm/seeing_px <= 1.5 (preregistered original)", cut="c5_0.7-1.5"),
        Variant("C2_r1.0", "threshold", "C2 isolation radius 1.0 arcsec", cut="c2_r1.0"),
        Variant("C2_r2.0", "threshold", "C2 isolation radius 2.0 arcsec", cut="c2_r2.0"),
        Variant("sat_dx_x0.5", "threshold", "satellite d_x thresholds x0.5 (matches with d_x <= 0.5 x class limit)",
                sat_scale=0.5),
        Variant("sat_dx_x2", "threshold", "satellite d_x thresholds x2", sat_scale=2.0,
                unavailable="needs d_x of unmatched flashes; satlabels store d_x only for matches within the frozen "
                            "threshold (relabelling required)"),
        Variant("ast_r5", "threshold", "asteroid label radius 5 arcsec (alert ssdistnr and current catalogue)",
                ast_r=5.0),
        Variant("ast_r20", "threshold", "asteroid label radius 20 arcsec (alert ssdistnr and current catalogue)",
                ast_r=20.0),
        Variant("noC7", "threshold", "C7 (IRSA infobits == 0) not applied", cut="noC7"),
        Variant("odd_nights", "split", "odd nights (1st, 3rd, ... of the sorted image nights)", subset="odd"),
        Variant("even_nights", "split", "even nights (2nd, 4th, ...)", subset="even"),
        Variant("first_half", "split", "first half of the survey (earlier ceil(n/2) image nights)", subset="first_half"),
        Variant("second_half", "split", "second half of the survey (later floor(n/2) image nights)", subset="second_half"),
    ]
    v += [Variant(f"year_{y}", "year", f"only {y}", subset=f"year{y}") for y in years]
    v += [Variant(f"loyo_{y}", "loyo", f"all years except {y}", subset=f"loyo{y}") for y in years]
    v += [
        Variant("gal_b_gt_20", "sample", "images with |b| > 20 deg only (Galactic plane dropped)", subset="gal20"),
        Variant("include_truncated", "sample", "truncated tarball nights included", trunc=True),
        Variant("area_only_pooled", "estimator", "no strata, pooled night bootstrap (preregistration section 7)",
                estimator="area_pooled"),
        Variant("area_only_night", "estimator", "no strata except night (within-night, image area only)",
                estimator="area_night"),
        Variant("depth_weighted", "estimator", "base strata, image area x 10^(0.6 maglimit), pooled night bootstrap",
                estimator="depth"),
        Variant("hemispheric", "estimator", "E = N x mean over exposures of the hemisphere fraction in the region",
                estimator="hemi"),
    ]
    return v


# ---------------------------------------------------------------------------
# Inputs: nights, C2 tables, labels, coverage
# ---------------------------------------------------------------------------

def select_truncated(root: Path, nights_arg, open_main: bool) -> list[str]:
    """Truncated nights eligible under the blind rule (tuning only unless open_main)."""
    alerts = root / "data" / "alerts"
    if nights_arg:
        nights = sorted(nights_arg)
    else:
        nights = sorted(p.name for p in alerts.glob("*") if p.is_dir() and (p / "done.json").exists())
        if not open_main:
            nights = [n for n in nights if blind.is_tuning(n)]
    out = []
    for n in nights:
        if not blind.is_tuning(n) and not open_main:
            continue
        done = alerts / n / "done.json"
        try:
            trunc = bool(json.loads(done.read_text()).get("truncated", False)) if done.exists() else False
        except Exception:
            trunc = False
        if trunc:
            out.append(n)
    return out


def load_c2(root: Path, radius: float, directory: Path | None):
    """C2Table for ``radius`` (the frozen 1.5" one from data/c2, others from directory) or (None, reason)."""
    try:
        if directory is None:
            return cuts.C2Table(root), ""
        manifest = Path(directory) / cuts.C2_MANIFEST
        if not manifest.exists():
            return None, (f"no C2 table for radius {radius}\" at {directory} "
                          f"(build: src/build_c2.py --radius-arcsec {radius} --out-dir {directory})")
        meta = json.loads(manifest.read_text())
        if abs(float(meta.get("radius_arcsec", NAN)) - radius) > 1e-9:
            return None, f"{directory} was built for radius {meta.get('radius_arcsec')}\", not {radius}\""
        tbl = cuts.C2Table.__new__(cuts.C2Table)
        tbl.dir = Path(directory)
        tbl.nights = meta["nights"]
        return tbl, ""
    except FileNotFoundError as exc:
        return None, str(exc)


class Images:
    """Image coverage reduced to what the estimators need.

    ``table``: one row per (trunc, gal20, night, year, fid, magbin, gal_band, ecl_band) with the summed
    image area ``a``, depth-weighted area ``dw``, image count ``n`` and, per region, the area inside it
    ``ar_<region>``, its depth-weighted form ``dar_<region>`` and the summed hemisphere fraction
    ``h_<region>``.  Every estimator is a sum over images, so nothing is lost, and memory no longer
    grows with the number of images.  ``flash_images``: the rows of the images that hold a candidate
    flash.  ``sample``: full rows of a few nights, for the self-check against shadow_stat.
    """

    def __init__(self, cache: Path, nights: list[str], root: Path, trunc_nights: list[str],
                 flash_pids: np.ndarray, hemi_samples: int | None, sample_nights: int = 5,
                 batch_rows: int = 250_000):
        import pyarrow.parquet as pq

        def night_pids(n):
            return pq.read_table(root / "data" / "alerts" / n / "pids.parquet", columns=["pid"]) \
                .column(0).to_numpy().astype(np.int64)

        pf = pq.ParquetFile(cache)
        cols = IMAGE_COLS + [f"frac_{r}" for r in REGION_NAMES]
        missing = [c for c in cols if c not in pf.schema_arrow.names]
        if missing:
            raise SystemExit(f"coverage cache {cache} lacks {len(missing)} columns (e.g. {missing[0]}); "
                             "rerun with --rebuild-coverage (the calibration needs all twelve placebo regions)")
        sel = np.unique(np.concatenate([night_pids(n) for n in nights]))
        seen = np.zeros(len(sel), dtype=bool)
        flash_pids = np.unique(flash_pids)
        trunc_pids = [np.unique(night_pids(n)) for n in trunc_nights]
        self.hemi = None
        jd_all = None
        if hemi_samples:
            jd_all = np.unique(pf.read(columns=["obsjd_mid"]).column(0).to_numpy())
            t = time.time()
            self.hemi = hemispheric_fractions_all(jd_all, hemi_samples)
            self.jd = jd_all
            print(f"hemispheric fractions: {len(jd_all)} exposures x {hemi_samples} directions, "
                  f"{time.time() - t:.0f}s", flush=True)

        parts, flash_parts, sample_parts, sample_set = [], [], [], None
        trunc_hits = np.zeros(len(trunc_nights), dtype=np.int64)
        for batch in pf.iter_batches(batch_size=batch_rows, columns=cols):
            pid = batch.column("pid").to_numpy().astype(np.int64)
            pos = np.minimum(np.searchsorted(sel, pid), len(sel) - 1)
            rows = np.flatnonzero(sel[pos] == pid)
            _, first = np.unique(pos[rows], return_index=True)
            rows = rows[np.sort(first)]
            rows = rows[~seen[pos[rows]]]
            seen[pos[rows]] = True
            if not len(rows):
                continue
            df = batch.to_pandas().iloc[rows].reset_index(drop=True)
            pid = df["pid"].to_numpy(dtype=np.int64)
            trunc = np.zeros(len(df), dtype=np.int16)
            for k, p in enumerate(trunc_pids):
                m = np.isin(pid, p)
                trunc[m] = k + 1
                trunc_hits[k] += int(m.sum())
            df["gal20"] = np.abs(df["gal_lat_deg"].to_numpy(dtype=float)) > GAL_PLANE_DEG
            if sample_set is None:
                sample_set = np.unique(df["night"].to_numpy())[:sample_nights]
            sample_parts.append(df[df["night"].isin(sample_set) & (trunc == 0)])
            flash_parts.append(df.loc[np.isin(pid, flash_pids), IMAGE_COLS + ["gal20"]])

            a = df["area_deg2"].to_numpy(dtype=float)
            dw = a * 10.0 ** (0.6 * df["maglimit"].to_numpy(dtype=float))
            sums = {"a": a, "dw": dw, "n": np.ones(len(df))}
            exp = np.searchsorted(jd_all, df["obsjd_mid"].to_numpy(dtype=float)) if self.hemi else None
            for r in REGION_NAMES:
                frac = df[f"frac_{r}"].to_numpy(dtype=float)
                sums[f"ar_{r}"] = a * frac
                sums[f"dar_{r}"] = dw * frac
                if self.hemi:
                    sums[f"h_{r}"] = self.hemi[r][exp]
            keys = pd.DataFrame({"trunc": trunc, **{k: df[k].to_numpy() for k in AGG_KEYS[1:]}})
            parts.append(pd.concat([keys, pd.DataFrame(sums)], axis=1).groupby(AGG_KEYS, sort=False).sum())
        if not parts:
            raise SystemExit(f"coverage cache {cache} has no image of the selected nights")
        self.table = pd.concat(parts).groupby(level=AGG_KEYS, sort=True).sum().reset_index()
        self.flash_images = pd.concat(flash_parts, ignore_index=True)
        self.sample = pd.concat(sample_parts, ignore_index=True)
        self.pid_fraction = float(seen.mean())
        self.trunc_fraction = [float(h) / max(1, len(p)) for h, p in zip(trunc_hits, trunc_pids)]


# ---------------------------------------------------------------------------
# Per-night cuts and labels
# ---------------------------------------------------------------------------

def _star_mask(S: pd.DataFrame) -> np.ndarray:
    ps1 = ((cuts._num(S, "distpsnr1") >= 0) & (cuts._num(S, "distpsnr1") <= _T0.star_max_distpsnr1)
           & (cuts._num(S, "sgscore1") >= _T0.star_min_sgscore1))
    gaia = (cuts._num(S, "neargaia") >= 0) & (cuts._num(S, "neargaia") <= _T0.star_max_neargaia)
    return (ps1 | gaia).to_numpy(dtype=bool)


def process_night(root: Path, night: str, specs: list[CutSpec], c2s: dict, sat_dir: Path, ast_dir: Path,
                  trunc: bool, selfcheck: bool = False):
    """C1-C7 under every cut spec and the stored labels for one night.

    Returns (rows, counters, check): ``rows`` is the union over specs of g/r survivors that could still
    be unexplained under some label variant (not train, not star, not an asteroid within 5", not a
    satellite at d_x x0.5), with one ``ok_<spec>`` flag per cut spec; ``counters[spec] = (n_g_r_survivors,
    n_survivors_without_labels)``.
    """
    import pyarrow.parquet as pq

    d = root / "data" / "alerts" / night
    df = pq.read_table(d / "oneoff.parquet").to_pandas()
    irsa = cuts._irsa_for_night(root, night)
    work = cuts.join_irsa(df, irsa)
    fixed = (cuts._c1_mask(work) & cuts._c4_mask(work, _T0) & cuts._c6_mask(work)).fillna(False).to_numpy(bool)
    m2 = {r: cuts._c2_mask(work, tbl.night_counts(night, df["candid"])).fillna(False).to_numpy(bool)
          for r, tbl in c2s.items()}
    m3, m5, m7 = {}, {}, {True: cuts._c7_mask(work, _T0).fillna(False).to_numpy(bool),
                          False: np.ones(len(work), dtype=bool)}
    ratio = pd.Series(np.nan, index=work.index)
    ok = {}
    for s in specs:
        if s.c2_radius not in m2:
            continue
        if s.drb_min not in m3:
            m3[s.drb_min] = cuts._c3_mask(work, cuts.Thresholds(drb_min=s.drb_min)).fillna(False).to_numpy(bool)
        key5 = (s.fwhm_lo, s.fwhm_hi)
        if key5 not in m5:
            m5[key5] = cuts._c5_mask(work, cuts.Thresholds(fwhm_lo=s.fwhm_lo, fwhm_hi=s.fwhm_hi),
                                     ratio).fillna(False).to_numpy(bool)
        ok[s.name] = fixed & m2[s.c2_radius] & m3[s.drb_min] & m5[key5] & m7[s.c7]
    check = None
    if selfcheck:
        check = {}
        for s in specs:
            if s.name not in ok or s.name == "noC7":  # apply_cuts cannot switch C7 off
                continue
            surv, _ = cuts.apply_cuts(df, irsa=irsa, night=night, neighbour_count=c2s[s.c2_radius].night_counts(
                night, df["candid"]), thr=cuts.Thresholds(drb_min=s.drb_min, fwhm_lo=s.fwhm_lo, fwhm_hi=s.fwhm_hi))
            mine = work.loc[ok[s.name], "candid"]
            check[s.name] = {"apply_cuts": int(len(surv)), "mine": int(len(mine)),
                             "identical": bool(set(surv["candid"]) == set(mine))}
    any_ok = np.zeros(len(work), dtype=bool)
    for a in ok.values():
        any_ok |= a
    any_ok &= work["fid"].isin(FIDS).to_numpy()
    counters = {s.name: (0, 0) for s in specs}
    idx = np.flatnonzero(any_ok)
    if not len(idx):
        return None, counters, check
    keep_cols = [c for c in ("candid", "pid", "ra", "dec", "jd", "fid", "ssdistnr", "distpsnr1", "sgscore1",
                             "neargaia") if c in work.columns]
    S = work.iloc[idx][keep_cols].reset_index(drop=True)
    for name, a in ok.items():
        S[f"ok_{name}"] = a[idx]

    cand = S["candid"]
    sat = pq.read_table(sat_dir / f"{night}.parquet", columns=SAT_COLS).to_pandas() \
        .drop_duplicates("candid").set_index("candid")
    ast = pq.read_table(ast_dir / f"{night}.parquet", columns=AST_COLS).to_pandas() \
        .drop_duplicates("candid").set_index("candid")
    has_sat = cand.isin(sat.index).to_numpy()
    has_ast = cand.isin(ast.index).to_numpy()
    S["satellite_match"] = cand.map(sat["satellite_match"]).eq(True)
    S["sat_class"] = cand.map(sat["sat_class"]).astype(object).where(has_sat, "none")
    S["d_x_arcsec"] = pd.to_numeric(cand.map(sat["d_x_arcsec"]), errors="coerce")
    S["asteroid_now"] = cand.map(ast["asteroid_now"]).eq(True)
    S["ast_offset_arcsec"] = pd.to_numeric(cand.map(ast["ast_offset_arcsec"]), errors="coerce")

    train_frame = df.loc[cuts._c1_mask(df).to_numpy()]
    lab = cuts.label_groups(S.copy(), train_frame=train_frame)
    train = lab["is_train"].to_numpy(bool)
    star = _star_mask(S)
    S["is_train"] = train
    S["star"] = star
    S["trunc"] = bool(trunc)

    relevant = ~star & ~train & ~(has_sat & has_ast)
    for name in ok:
        flag = S[f"ok_{name}"].to_numpy(bool)
        counters[name] = (int(flag.sum()), int((flag & relevant).sum()))
    ssd = pd.to_numeric(S["ssdistnr"], errors="coerce")
    ast5 = ((ssd >= 0) & (ssd <= 5.0)) | (S["ast_offset_arcsec"] <= 5.0)
    dx_lim = S["sat_class"].map(run_satlabel.DX_MAX_ARCSEC).astype(float)
    sat05 = S["satellite_match"] & (S["d_x_arcsec"] <= 0.5 * dx_lim)
    keep = ~train & ~star & ~ast5.to_numpy(bool) & ~sat05.to_numpy(bool)
    return S.loc[keep].reset_index(drop=True), counters, check


# ---------------------------------------------------------------------------
# Estimators
# ---------------------------------------------------------------------------

class NightEstimator:
    """``shadow_stat.within_night_ratio`` on the aggregated image table.

    Same arithmetic and the same bootstrap draws (same seed -> identical numbers); the image
    groupby is done once and shared between the thirteen regions of a calibration.
    """

    def __init__(self, table: pd.DataFrame, strata_cols):
        self.keys = list(strata_cols) + ["night"]
        self.agg = table.groupby(self.keys, sort=False)[["a"] + [f"ar_{r}" for r in REGION_NAMES]].sum()

    def run(self, flashes: pd.DataFrame, region: str, n_reps: int, seed: int, chunk_reps: int = 500) -> dict:
        counts = flashes.groupby(self.keys, sort=False)[f"in_{region}"].agg(["size", "sum"])
        strata = self.agg[["a", f"ar_{region}"]].rename(columns={f"ar_{region}": "ar"}).join(counts)
        strata = strata.fillna({"size": 0, "sum": 0})
        strata["e"] = np.where(strata["a"] > 0, strata["size"] / strata["a"] * strata["ar"], 0.0)
        per_night = strata.groupby(level="night")[["sum", "e"]].sum()
        o = per_night["sum"].to_numpy(dtype=float)
        e = per_night["e"].to_numpy(dtype=float)
        return _bootstrap_pairs(o, e, n_reps, seed, chunk_reps, int(len(strata)))


def _bootstrap_pairs(o, e, n_reps, seed, chunk_reps, n_strata) -> dict:
    o_tot, e_tot = float(o.sum()), float(e.sum())
    rng = np.random.default_rng(seed)
    n = len(o)
    res = {"R": o_tot / e_tot if e_tot > 0 else NAN, "O": o_tot, "E": e_tot, "ci_lo": NAN, "ci_hi": NAN,
           "p_two_sided": NAN, "boot_var": NAN, "n_nights": n, "n_strata": n_strata}
    if n == 0:
        return res
    reps = []
    for lo in range(0, n_reps, chunk_reps):
        idx = rng.integers(0, n, size=(min(chunk_reps, n_reps - lo), n))
        with np.errstate(divide="ignore", invalid="ignore"):
            reps.append(o[idx].sum(axis=1) / e[idx].sum(axis=1))
    reps = np.concatenate(reps)
    finite = reps[np.isfinite(reps)]
    if finite.size:
        res["ci_lo"] = float(np.percentile(finite, 2.5))
        res["ci_hi"] = float(np.percentile(finite, 97.5))
        res["p_two_sided"] = float(min(1.0, 2.0 * min(np.mean(finite < 1.0), np.mean(finite > 1.0))))
        res["boot_var"] = float(np.var(finite, ddof=1)) if finite.size > 1 else NAN
    return res


def pooled_estimate(table, flashes, region, n_reps, seed, mode) -> dict:
    """Pooled night-bootstrap estimators of shadow_stat: area-only, depth-weighted, hemispheric."""
    weight, inside = {"area_pooled": ("a", "ar_"), "depth": ("dw", "dar_"), "hemi": ("n", "h_")}[mode]
    w = table[weight].to_numpy(dtype=float)
    stats = ss.build_sufficient_stats(table, flashes, region, stratify=mode == "depth",
                                      image_weight=w, region_frac=table[inside + region].to_numpy(dtype=float) / w,
                                      stratum_cols=rst.BASE_STRATA)
    res = ss.bootstrap_from_stats(stats, n_reps=n_reps, seed=seed)
    reps = res.pop("reps")
    finite = reps[np.isfinite(reps)]
    res["boot_var"] = float(np.var(finite, ddof=1)) if finite.size > 1 else NAN
    res["n_nights"] = int(len(stats["nights"]))
    return res


def hemispheric_fractions_all(jd_unique: np.ndarray, n_samples: int, chunk: int = 500) -> dict:
    """``shadow_stat.hemispheric_fractions`` for all twelve+1 regions in one pass over the exposures."""
    template = ss._fibonacci_hemisphere(n_samples)
    out = {r: np.empty(len(jd_unique)) for r in REGION_NAMES}
    for lo in range(0, len(jd_unique), chunk):
        jd = jd_unique[lo: lo + chunk]
        sun_unit, dist, eps = cov._sun_of_date(jd)
        obs = cov._observer_of_date(jd)
        up = obs / np.linalg.norm(obs, axis=1, keepdims=True)
        east = np.column_stack([-up[:, 1], up[:, 0], np.zeros(len(jd))])
        east /= np.linalg.norm(east, axis=1, keepdims=True)
        north = np.cross(up, east)
        dirs = (template[None, :, 0:1] * east[:, None, :] + template[None, :, 1:2] * north[:, None, :]
                + template[None, :, 2:3] * up[:, None, :])
        dirs /= np.linalg.norm(dirs, axis=-1, keepdims=True)
        cls = cov._classify_units(dirs, obs[:, None, :], sun_unit[:, None, :], dist[:, None], eps[:, None])
        for r in REGION_NAMES:
            out[r][lo: lo + len(jd)] = cls[r].mean(axis=1)
    return out


def calibrate(real: dict, placebos: list[dict]) -> dict:
    try:
        return ss.calibrated_significance(real["R"], real["boot_var"], [p["R"] for p in placebos],
                                          [p["boot_var"] for p in placebos])
    except ValueError:
        return {"sigma_sys": NAN, "z_calibrated": NAN, "p_calibrated": NAN, "placebo_mean": NAN,
                "z_centred": NAN, "p_centred": NAN, "n_placebos": 0}


def make_row(name, family, description, status="ok", note="", real=None, cal=None, n_flashes=0, seconds=NAN):
    row = {c: NAN for c in ROW_COLS}
    row.update(variant=name, family=family, status=status, note=note, description=description,
               n_flashes=int(n_flashes), seconds=round(seconds, 1) if seconds == seconds else NAN)
    if real is not None:
        row.update(n_nights=real["n_nights"], O=real["O"], E=real["E"], R=real["R"], ci_lo=real["ci_lo"],
                   ci_hi=real["ci_hi"], boot_sd=math.sqrt(real["boot_var"]) if real["boot_var"] == real["boot_var"]
                   else NAN, p_bootstrap=real["p_two_sided"])
    if cal is not None:
        row.update({k: cal[k] for k in ("sigma_sys", "z_calibrated", "p_calibrated", "placebo_mean",
                                        "z_centred", "p_centred", "n_placebos")})
    return row


def reverse_rows(plc: list[dict], n_flashes: int = 0) -> list[dict]:
    """The reverse test: each placebo region as the 'shadow', calibrated on the other eleven."""
    rows, zs, zcs = [], [], []
    for k, off in enumerate(cov.PLACEBO_SHIFTS_DEG):
        others = [p for j, p in enumerate(plc) if j != k]
        cal = calibrate(plc[k], others)
        rows.append(make_row(f"reverse_{cov.placebo_tag(off)}", "reverse",
                             f"placebo region at {off:+.0f} deg ecliptic longitude treated as the shadow; "
                             "sigma_sys and the centring mean from the other 11 placebos",
                             real=plc[k], cal=cal, n_flashes=n_flashes))
        zs.append(cal["z_calibrated"])
        zcs.append(cal["z_centred"])
    zs, zcs = np.array(zs), np.array(zcs)
    pc = np.array([r["p_calibrated"] for r in rows])
    pcc = np.array([r["p_centred"] for r in rows])
    r_all = np.array([p["R"] for p in plc], dtype=float)
    summary = make_row("reverse_summary", "reverse",
                       "summary of the 12 reverse-test rows (R = mean of placebo R, ci = min/max; z columns = RMS "
                       "of the leave-one-out z; p columns = fraction of placebos with p < 0.05, expected 0.05)")
    summary.update(R=float(np.nanmean(r_all)), ci_lo=float(np.nanmin(r_all)), ci_hi=float(np.nanmax(r_all)),
                   z_calibrated=float(np.sqrt(np.nanmean(zs ** 2))), z_centred=float(np.sqrt(np.nanmean(zcs ** 2))),
                   p_calibrated=float(np.nanmean(pc < 0.05)), p_centred=float(np.nanmean(pcc < 0.05)),
                   n_placebos=len(rows),
                   note=(f"max |z_calibrated| = {np.nanmax(np.abs(zs)):.2f}, max |z_centred| = "
                         f"{np.nanmax(np.abs(zcs)):.2f}; fraction with p < 0.0027: "
                         f"{np.nanmean(pc < 0.0027):.3f} (calibrated), {np.nanmean(pcc < 0.0027):.3f} (centred)"))
    return rows + [summary]


# ---------------------------------------------------------------------------
# Variant evaluation
# ---------------------------------------------------------------------------

def night_year_predicate(key: str, nights: np.ndarray):
    """Predicate f(night_array, year_array) of a night/year subset (``nights`` sorted, all image nights)."""
    if key.startswith("year"):
        year = int(key[4:])
        return lambda n, y: y == year
    if key.startswith("loyo"):
        year = int(key[4:])
        return lambda n, y: y != year
    n_first = int(math.ceil(len(nights) / 2))
    if key == "odd":
        return lambda n, y: np.searchsorted(nights, n) % 2 == 0
    if key == "even":
        return lambda n, y: np.searchsorted(nights, n) % 2 == 1
    if key == "first_half":
        return lambda n, y: np.searchsorted(nights, n) < n_first
    return lambda n, y: np.searchsorted(nights, n) >= n_first


def variant_flash_mask(U: pd.DataFrame, v: Variant) -> np.ndarray:
    """unexplained_now under the variant's cuts and label thresholds (primary g+r rows only)."""
    ok = U[f"ok_{v.cut}"].to_numpy(bool)
    if not v.trunc:
        ok = ok & ~U["trunc"].to_numpy(bool)
    ssd = pd.to_numeric(U["ssdistnr"], errors="coerce")
    ast = ((ssd >= 0) & (ssd <= v.ast_r)) | (U["ast_offset_arcsec"] <= v.ast_r)
    if v.sat_scale == 1.0:
        sat = U["satellite_match"]
    else:
        lim = U["sat_class"].map(run_satlabel.DX_MAX_ARCSEC).astype(float)
        sat = U["satellite_match"] & (U["d_x_arcsec"] <= v.sat_scale * lim)
    return ok & ~U["is_train"].to_numpy(bool) & ~U["star"].to_numpy(bool) & ~ast.to_numpy(bool) \
        & ~sat.to_numpy(bool) & U["fid"].isin(FIDS).to_numpy()


class Runner:
    def __init__(self, U, table, n_boot, seed):
        self.U, self.table_all = U, table
        self.table_base = table[table["trunc"] == 0]
        self.n_boot, self.seed0 = n_boot, seed + CAL_SEED_OFFSET
        self._night_cache: dict = {}

    def run(self, v: Variant):
        t0 = time.time()
        fl = self.U.loc[variant_flash_mask(self.U, v)]
        table = self.table_all if v.trunc else self.table_base
        if v.estimator in ("eclnight", "area_night"):
            cols = tuple(rst.ECL_STRATA) if v.estimator == "eclnight" else ()
            if v.subset == "all":
                key = (v.trunc, cols)
                if key not in self._night_cache:
                    self._night_cache[key] = NightEstimator(table, cols)
                est = self._night_cache[key]
            elif v.subset == "gal20":
                est = NightEstimator(table[table["gal20"]], cols)
                fl = fl.loc[fl["gal20"].to_numpy(bool)]
            else:
                pred = night_year_predicate(v.subset, np.unique(table["night"].to_numpy()))
                est = NightEstimator(table[pred(table["night"].to_numpy(), table["year"].to_numpy())], cols)
                fl = fl.loc[pred(fl["night"].to_numpy(), fl["year"].to_numpy())]

            def call(region, seed):
                return est.run(fl, region, self.n_boot, seed)
        elif v.subset != "all":
            raise ValueError(f"{v.name}: subsets are only supported for the within-night estimator")
        else:
            def call(region, seed):
                return pooled_estimate(table, fl, region, self.n_boot, seed, v.estimator)
        results = [call(region, self.seed0 + i) for i, region in enumerate(REGION_NAMES)]
        real, plc = results[0], results[1:]
        row = make_row(v.name, v.family, v.description, real=real, cal=calibrate(real, plc),
                       n_flashes=len(fl), seconds=time.time() - t0)
        return row, results, plc


# ---------------------------------------------------------------------------
# Self-checks and resources
# ---------------------------------------------------------------------------

def peak_rss_mb() -> float:
    try:
        import resource

        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    except ImportError:
        return NAN


def cgroup_peak_mb():
    """Peak memory of the enclosing cgroup (the jobs.sh systemd scope), if the kernel exposes it."""
    try:
        line = next(x for x in Path("/proc/self/cgroup").read_text().splitlines() if x.startswith("0::"))
        return int(Path("/sys/fs/cgroup", line[3:].lstrip("/"), "memory.peak").read_text()) / 2 ** 20
    except Exception:
        return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=".", help="repo root containing data/ and results/")
    ap.add_argument("--tag", default="tuning", help="output tag -> <out-dir>/robustness_<tag>*.{csv,json}")
    ap.add_argument("--out-dir", default=None, help="default <root>/results")
    ap.add_argument("--nights", nargs="*", default=None, help="nights to process (default: all primary nights)")
    ap.add_argument("--exclude-nights", nargs="*", default=[],
                    help="primary nights to leave out (each must be justified in the doc, e.g. labels missing)")
    ap.add_argument("--open-main", action="store_true",
                    help="allow main-sample nights (only after the preregistration freeze amendment)")
    ap.add_argument("--coverage-cache", required=True,
                    help="coverage parquet of the selected nights with all calibration regions "
                         "(the main run's --coverage-cache); rebuilt if missing or with --rebuild-coverage")
    ap.add_argument("--rebuild-coverage", action="store_true")
    ap.add_argument("--satlabel-dir", default=None, help="default <root>/results/satlabels")
    ap.add_argument("--astlabel-dir", default=None, help="default <root>/results/astlabels")
    ap.add_argument("--c2-r1p0-dir", default=None, help="C2 tables at 1.0 arcsec (default <root>/data/c2_r1.0)")
    ap.add_argument("--c2-r2p0-dir", default=None, help="C2 tables at 2.0 arcsec (default <root>/data/c2_r2.0)")
    ap.add_argument("--n-boot", type=int, default=10_000)
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--hemi-samples", type=int, default=512)
    ap.add_argument("--variants", default=None, help="comma-separated variant names to run (default: all)")
    ap.add_argument("--no-selfcheck", action="store_true")
    args = ap.parse_args(argv)

    t_start = time.time()
    root = Path(args.root)
    out_dir = Path(args.out_dir) if args.out_dir else root / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    primary, skipped = rst.select_primary_nights(root, args.nights, args.open_main)
    print(f"primary nights: {len(primary)}; skipped truncated={len(skipped['truncated'])} "
          f"no_irsa={len(skipped['no_irsa'])} no_pids={len(skipped['no_pids'])}", flush=True)
    if args.exclude_nights:
        primary = [n for n in primary if n not in set(args.exclude_nights)]
        print(f"excluded by --exclude-nights: {args.exclude_nights}; {len(primary)} primary nights", flush=True)

    if not primary:
        raise SystemExit("no primary nights selected")

    sat_dir = Path(args.satlabel_dir) if args.satlabel_dir else root / "results" / "satlabels"
    ast_dir = Path(args.astlabel_dir) if args.astlabel_dir else root / "results" / "astlabels"
    alerts = root / "data" / "alerts"
    for kind, ldir in (("satellite", sat_dir), ("asteroid", ast_dir)):
        missing = [n for n in primary if (alerts / n / "oneoff.parquet").exists() and not (ldir / f"{n}.parquet").exists()]
        if missing:
            raise SystemExit(f"{len(missing)} nights lack {kind} labels in {ldir} (first {missing[0]})")
    try:
        import tracklets  # noqa: F401
    except ImportError:
        print("WARNING: tracklets not importable; train labels are all False (as in run_shadow_test)", flush=True)

    # C2 tables: frozen 1.5" plus the optional 1.0" / 2.0" variants.
    c2s, c2_notes = {}, {}
    base_c2, base_note = load_c2(root, 1.5, None)
    if base_c2 is None:
        raise SystemExit(base_note)
    base_c2.require(primary)
    c2s[1.5] = base_c2
    for radius, arg in ((1.0, args.c2_r1p0_dir), (2.0, args.c2_r2p0_dir)):
        directory = Path(arg) if arg else root / "data" / f"c2_r{radius}"
        tbl, note = load_c2(root, radius, directory)
        if tbl is not None:
            lacking = [n for n in primary if n not in tbl.nights]
            if lacking:
                tbl, note = None, f"{directory} lacks {len(lacking)} nights (first {lacking[0]})"
        if tbl is not None:
            c2s[radius] = tbl
        else:
            c2_notes[radius] = note
            print(f"C2 radius {radius}\": unavailable: {note}", flush=True)

    # Truncated nights: usable only with C2, both label files and coverage rows.
    trunc_all = select_truncated(root, args.nights, args.open_main)
    trunc_ok, trunc_why = [], {}
    for n in trunc_all:
        miss = [what for what, ok in (
            ("oneoff", (alerts / n / "oneoff.parquet").exists()), ("pids", (alerts / n / "pids.parquet").exists()),
            ("irsa", rst.irsa_path(root, n).exists()), ("c2", n in base_c2.nights),
            ("satlabels", (sat_dir / f"{n}.parquet").exists()), ("astlabels", (ast_dir / f"{n}.parquet").exists())) if not ok]
        if miss:
            trunc_why[n] = miss
        else:
            trunc_ok.append(n)
    print(f"truncated nights: {len(trunc_all)} candidates, {len(trunc_ok)} with labels and C2", flush=True)

    import pyarrow.parquet as pq

    cache = Path(args.coverage_cache)
    if args.rebuild_coverage or not cache.exists():
        print(f"coverage: building {cache} (rebuild requested or cache missing)", flush=True)
        rst.build_coverage(root, primary + trunc_ok, cache, rebuild=True)

    # Per-night cuts + labels.
    specs = [s for s in CUT_SPECS if s.c2_radius in c2s]
    parts, counters = [], {s.name: [0, 0] for s in CUT_SPECS}
    checks, t_nights = {}, time.time()
    todo = [(n, False) for n in primary] + [(n, True) for n in trunc_ok]
    for i, (n, is_trunc) in enumerate(todo):
        if not (alerts / n / "oneoff.parquet").exists():
            continue
        rows, cnt, chk = process_night(root, n, specs, c2s, sat_dir, ast_dir, is_trunc,
                                       selfcheck=(not args.no_selfcheck and not checks))
        if chk:
            checks = chk
            print(f"selfcheck (night {n}): {json.dumps(chk)}", flush=True)
        for k, (a, b) in cnt.items():
            counters[k][0] += a
            counters[k][1] += b
        if rows is not None:
            parts.append(rows)
        if (i + 1) % 20 == 0 or i + 1 == len(todo):
            print(f"nights {i + 1}/{len(todo)}: kept {sum(len(p) for p in parts)} flash rows, "
                  f"{time.time() - t_nights:.0f}s", flush=True)
    if not parts:
        raise SystemExit("no candidate flashes survived any cut variant")
    U = pd.concat(parts, ignore_index=True)
    del parts
    ok_cols = [f"ok_{s.name}" for s in CUT_SPECS]
    for c in ok_cols:
        if c not in U.columns:
            U[c] = False

    want = set(args.variants.split(",")) if args.variants else None
    hemi_wanted = want is None or "hemispheric" in want
    img = Images(cache, primary + trunc_ok, root, trunc_ok, U["pid"].to_numpy(),
                 args.hemi_samples if hemi_wanted else None)
    if img.pid_fraction < 0.95:
        print(f"WARNING: cache covers only {img.pid_fraction:.3f} of the selected pids", flush=True)
    table_img = img.table
    bad = [k + 1 for k, f in enumerate(img.trunc_fraction) if f < 0.95]
    if bad:
        for k in bad:
            trunc_why[trunc_ok[k - 1]] = ["coverage"]
        table_img = table_img[~table_img["trunc"].isin(bad)]
        drop = {trunc_ok[k - 1] for k in bad}
        trunc_ok = [n for n in trunc_ok if n not in drop]
    n_images = int(table_img["n"].sum())
    print(f"images: {n_images} ({table_img['night'].nunique()} nights) -> {len(table_img)} aggregate rows", flush=True)

    n_before = len(U)
    U = rst.prepare_flashes(U, img.flash_images)
    U["gal20"] = U["pid"].map(img.flash_images.set_index("pid")["gal20"]).astype(bool)
    print(f"flashes: {len(U)} prepared ({n_before - len(U)} dropped without image)", flush=True)
    if hemi_wanted and not args.no_selfcheck:
        m = min(40, len(img.jd))
        ref = ss.hemispheric_fractions(img.jd[:m], "umbra_42164", n_samples=args.hemi_samples)
        checks["hemi_vs_shadow_stat"] = bool(np.allclose(ref, img.hemi["umbra_42164"][:m], atol=0, rtol=1e-12))

    # Availability of the cut variants.
    base_unl = counters["base"][1]
    if base_unl:
        raise SystemExit(f"{base_unl} baseline survivors lack satellite/asteroid labels; run the labellers first")
    cut_rows, avail = [], {}
    for s in CUT_SPECS:
        n_ok, n_unl = counters[s.name]
        if s.c2_radius not in c2s:
            reason = c2_notes.get(s.c2_radius, "C2 table missing")
        elif n_unl:
            reason = (f"{n_unl} g+r survivors (not star/train) have no satellite/asteroid label: label files "
                      "cover only the frozen-cut survivors, and relabelling is not allowed here")
        else:
            reason = ""
        avail[s.name] = reason
        n_unexp = int(variant_flash_mask(U, Variant("x", "x", "", cut=s.name)).sum())
        cut_rows.append({"cut_variant": s.name, "drb_min": s.drb_min, "fwhm_lo": s.fwhm_lo, "fwhm_hi": s.fwhm_hi,
                         "c2_radius": s.c2_radius, "c7": s.c7, "loosens": s.loosens, "n_survivors_gr": n_ok,
                         "n_survivors_without_labels": n_unl, "n_unexplained_now_gr": n_unexp if not reason else None,
                         "runnable": not bool(reason), "reason": reason})

    years = sorted(int(y) for y in table_img.loc[table_img["trunc"] == 0, "year"].unique())
    variants = build_variants(years)
    if want is not None:
        unknown = want - {v.name for v in variants} - {"reverse"}
        if unknown:
            raise SystemExit(f"unknown variants: {sorted(unknown)}")
        variants = [v for v in variants if v.name in want or v.name == "baseline"]

    runner = Runner(U, table_img, args.n_boot, args.seed)
    table, baseline_plc, baseline_n = [], None, 0
    for v in variants:
        reason = v.unavailable or avail.get(v.cut, "")
        if v.trunc and not trunc_ok:
            missing = "; ".join(f"{n}: {'/'.join(w)}" for n, w in list(trunc_why.items())[:3])
            reason = (f"no truncated night is usable: {len(trunc_all)} candidates, "
                      + (f"lacking e.g. {missing}" if missing else "none selected"))
        if reason:
            table.append(make_row(v.name, v.family, v.description, status="not_run", note=reason))
            print(f"{v.name}: not run: {reason}", flush=True)
            continue
        row, results, plc = runner.run(v)
        table.append(row)
        if v.name == "baseline":
            baseline_plc, baseline_n = plc, row["n_flashes"]
            if not args.no_selfcheck:
                # shadow_stat.within_night_ratio on raw image rows of a few nights vs the aggregate path.
                nights = set(img.sample["night"])
                fl = U.loc[variant_flash_mask(U, v) & U["night"].isin(nights).to_numpy()]
                ref = ss.within_night_ratio(img.sample, fl, REGION_NAMES[0], stratum_cols=rst.ECL_STRATA,
                                            n_reps=args.n_boot, seed=runner.seed0)
                sub = table_img[(table_img["trunc"] == 0) & table_img["night"].isin(nights)]
                mine = NightEstimator(sub, rst.ECL_STRATA).run(fl, REGION_NAMES[0], args.n_boot, runner.seed0)
                checks["night_estimator_vs_shadow_stat"] = {
                    k: bool(np.isclose(ref[k], mine[k], rtol=1e-9, equal_nan=True))
                    for k in ("R", "O", "E", "ci_lo", "ci_hi", "boot_var")}
                checks["night_estimator_vs_shadow_stat"]["nights"] = len(nights)
                checks["night_estimator_vs_shadow_stat"]["flashes"] = int(len(fl))
                print(f"selfcheck NightEstimator vs within_night_ratio: {checks['night_estimator_vs_shadow_stat']}",
                      flush=True)
        print(f"{v.name}: N={row['n_flashes']} nights={row['n_nights']} O={row['O']:.0f} E={row['E']:.1f} "
              f"R={row['R']:.3f} [{row['ci_lo']:.3f},{row['ci_hi']:.3f}] z={row['z_calibrated']:.2f} "
              f"z_c={row['z_centred']:.2f} ({row['seconds']}s)", flush=True)
    if baseline_plc is not None:
        table += reverse_rows(baseline_plc, n_flashes=int(baseline_n))

    order = {v.name: i for i, v in enumerate(variants)}
    table.sort(key=lambda r: order.get(r["variant"], 10 ** 6))
    out = pd.DataFrame(table, columns=ROW_COLS)
    out.to_csv(out_dir / f"robustness_{args.tag}.csv", index=False)
    pd.DataFrame(cut_rows).to_csv(out_dir / f"robustness_{args.tag}_cutvariants.csv", index=False)
    summary = {
        "tag": args.tag, "open_main": bool(args.open_main), "n_boot": args.n_boot, "seed": args.seed,
        "n_primary_nights": len(primary), "primary_nights_first_last": [primary[0], primary[-1]],
        "truncated_candidates": len(trunc_all), "truncated_used": len(trunc_ok),
        "n_images": n_images, "n_candidate_flash_rows": int(len(U)),
        "excluded_nights": args.exclude_nights,
        "n_variant_rows": int((out["status"] == "ok").sum()), "n_not_run": int((out["status"] == "not_run").sum()),
        "not_run": {r["variant"]: r["note"] for r in table if r["status"] == "not_run"},
        "selfchecks": checks,
        "seconds": round(time.time() - t_start, 1),
        "peak_rss_mb": round(peak_rss_mb()),
        "cgroup_peak_mb": (round(cgroup_peak_mb()) if cgroup_peak_mb() is not None else None),
        "command": "python src/run_robustness.py " + " ".join(sys.argv[1:] if argv is None else argv),
    }
    (out_dir / f"robustness_{args.tag}_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
