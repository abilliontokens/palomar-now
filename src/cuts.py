"""Candidate cuts C1-C7 and group labels (preregistration.md section 4).

Method: cuts are applied in the preregistered order to one night's
``oneoff.parquet`` joined on ``pid`` to IRSA ``ztf_current_meta_sci``
(``seeing`` [arcsec], ``infobits``, ``maglimit``).  Every cut records how many
rows it removed, per night and per filter (``fid``), as a long cut-flow table.
C2 (isolation) is a *separate* pass over the whole survey -- see
:func:`neighbour_counts_from_chunks`; :func:`apply_cuts` only consumes the
per-candid neighbour counts that pass produces, so it never silently skips
C2.  Group labels (train / satellite / asteroid / star / unexplained) are
applied afterwards by :func:`label_groups`, in preregistration priority order;
labelling removes nothing.

Sources: preregistration.md section 4 (defaults marked *(tuned)* live in
:class:`Thresholds`); Karpov & Peloton 2022 / Fink for the C3 scores and the
C6 ``distnr``/``magnr`` locus; docs/plan.md section 4 rule 6 (count every cut).
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, Iterator, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

PIXEL_SCALE_ARCSEC = 1.01  # ZTF pixel scale, preregistration section 4 C5


@dataclass(frozen=True)
class Thresholds:
    """Cut thresholds of preregistration section 4.  Values marked *(tuned)*
    there may be changed on tuning nights only, with the reason logged
    (docs/tuning_notes.md); the rest are fixed."""

    # C2 (fixed): no other kept alert within this radius, at any time.
    isolation_radius_arcsec: float = 1.5
    # C3 *(tuned)*: drb where it exists, else rb.
    drb_min: float = 0.5
    rb_min: float = 0.55
    # C4 (fixed)
    mindtoedge_min: float = 20.0  # pixels
    # C5 *(tuned, frozen 2026-12-22 on tuning evidence)*: fwhm in pixels vs
    # image seeing converted to pixels; see docs/tuning_notes.md.
    fwhm_lo: float = 0.6
    fwhm_hi: float = 1.6
    elong_max: float = 1.5
    # C6 (fixed) is the Karpov & Peloton locus coded in Fink; see _c6_mask.
    # C7 (fixed)
    infobits_required: int = 0
    # Group labels
    asteroid_max_ssdistnr: float = 10.0  # arcsec
    star_max_distpsnr1: float = 1.5  # arcsec, lower bound 0 (sentinels excluded)
    star_min_sgscore1: float = 0.5
    star_max_neargaia: float = 1.5  # arcsec to nearest Gaia source, [0, this]
    gaia_radius_arcsec: float = 1.5  # optional XMatch dossiers only


def _num(df: pd.DataFrame, name: str) -> pd.Series:
    """Column as float series (NaN where absent/unparseable), aligned to df."""
    if name not in df.columns:
        return pd.Series(np.nan, index=df.index, dtype=float)
    return pd.to_numeric(df[name], errors="coerce")


def _isdiffpos_ok(s: pd.Series) -> pd.Series:
    """Positive subtraction: ``isdiffpos`` is ``t``/``1`` (preregistration C1)."""
    if s.dtype == bool:
        return s.fillna(False)
    vals = s.astype(str).str.strip().str.lower()
    return vals.isin({"t", "1", "1.0", "true"})


# ---------------------------------------------------------------------------
# C2 isolation pass: neighbour counts within a radius, over all rows supplied
# ---------------------------------------------------------------------------
#
# Bounded-memory design for the full survey (tens of millions of rows):
# sky positions are processed one declination band at a time.  For each band
# the chunk factory is re-streamed and only rows within the band plus a halo
# of one search radius are kept, so peak memory is one band's rows (a 5-degree
# band is ~3% of the sphere), never the whole survey.  Within a band the
# angular-neighbour search uses exact 3-D unit vectors and a KD-tree, which
# handles RA wrap and the poles with no special cases.  The caller supplies
# *all* oneoff rows of *all* nights as the neighbour population: positive
# alerts with ndethist <= 2, so that a position with an ndethist==2 alert
# counts as a repeat (preregistration C2), even though C1 itself requires
# ndethist == 1.
#
# The full-survey pass is run once by build_c2.py, which writes one table per
# night (data/c2/<night>.parquet); the label/shadow runners read only their own
# night through :class:`C2Table`, so no process ever holds the survey's counts.
# :func:`neighbour_counts_for_files` is the small-input in-process variant (a
# handful of nights: tests, tuning scripts).


def _unit_vectors(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    cosdec = np.cos(dec)
    return np.column_stack([cosdec * np.cos(ra), cosdec * np.sin(ra), np.sin(dec)])


def iter_neighbour_bands(
    band_chunks: Callable[[float, float], Iterable[tuple]],
    radius_arcsec: float = 1.5,
    band_deg: float = 5.0,
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Stream neighbour counts one declination band at a time.

    ``band_chunks(lo, hi)`` is called once per band with the declination
    window ``[lo, hi)`` (band plus a one-radius halo) and returns an iterable
    of ``(key, ra, dec)`` array triples (degrees) that together contain every
    row of that window (extra rows are dropped here).  ``key`` is any 1-D
    array identifying the rows.  Yields ``(key, count)`` for every band that
    holds rows: the rows whose declination lies in the band -- each row falls
    in exactly one band -- with ``count`` the number of *other* rows within
    ``radius_arcsec`` (any time), NaN where ``ra`` is not finite (isolation
    cannot be proven; C2 then fails them).  Rows with a non-finite
    declination fall in no band and are never yielded.  Peak memory is one
    band's rows (a 5-degree band is a few percent of the sky).
    """
    from scipy.spatial import cKDTree

    chord = 2.0 * np.sin(np.deg2rad(radius_arcsec / 3600.0) / 2.0)
    halo_deg = radius_arcsec / 3600.0
    for lo in np.arange(-90.0, 90.0, band_deg):
        hi = min(lo + band_deg, 90.0)
        wlo, whi = lo - halo_deg, hi + halo_deg
        keys, ras, decs = [], [], []
        for key, ra, dec in band_chunks(wlo, whi):
            keep = (dec >= wlo) & (dec < whi)  # NaN dec: False
            if keep.any():
                keys.append(np.asarray(key)[keep])
                ras.append(ra[keep])
                decs.append(dec[keep])
        if not keys:
            continue
        key, ra, dec = np.concatenate(keys), np.concatenate(ras), np.concatenate(decs)
        del keys, ras, decs
        core = (dec >= lo) & (dec < hi if hi < 90.0 else dec <= hi)
        if not core.any():
            continue
        finite = np.isfinite(ra)  # dec is finite: it passed the window test
        xyz = _unit_vectors(ra[finite], dec[finite])
        tree = cKDTree(xyz)
        # Every queried row is in the tree, so it counts itself once.
        n_incl_self = tree.query_ball_point(xyz[core[finite]], r=chord, return_length=True)
        counts = np.full(len(key), np.nan)
        counts[core & finite] = n_incl_self - 1
        yield key[core], counts[core]


def neighbour_counts_from_chunks(
    chunk_factory: Callable[[], Iterable[pd.DataFrame]] | Iterable[pd.DataFrame],
    radius_arcsec: float = 1.5,
    band_deg: float = 5.0,
) -> pd.Series:
    """Per-candid count of *other* rows within ``radius_arcsec`` (any time).

    ``chunk_factory`` is called once per declination band and must return a
    fresh iterable of frames with columns ``candid``, ``ra``, ``dec`` (degrees)
    -- e.g. one frame per night read from parquet.  Passing a plain iterable
    of frames also works (it is re-iterated per band).  Returns a Series
    indexed by candid -- it holds one entry per row, so use it only for
    inputs of a few nights; the survey is counted by build_c2.py.  Rows with
    non-finite positions get NaN (isolation cannot be proven for them; C2
    then fails them).
    """
    if callable(chunk_factory):
        make_chunks = chunk_factory
    else:
        frames = list(chunk_factory)
        make_chunks = lambda: iter(frames)  # noqa: E731

    def band_chunks(lo: float, hi: float):
        for chunk in make_chunks():
            if len(chunk):
                yield (chunk["candid"].to_numpy(),
                       pd.to_numeric(chunk["ra"], errors="coerce").to_numpy(float),
                       pd.to_numeric(chunk["dec"], errors="coerce").to_numpy(float))

    counts: dict = {}
    for key, cnt in iter_neighbour_bands(band_chunks, radius_arcsec, band_deg):
        counts.update(zip(key.tolist(), cnt.tolist()))
    return pd.Series(counts, name="neighbour_count", dtype=float)


def neighbour_counts(df: pd.DataFrame, radius_arcsec: float = 1.5) -> pd.Series:
    """Neighbour counts within one frame (the banded machinery over one chunk)."""
    return neighbour_counts_from_chunks(lambda: [df[["candid", "ra", "dec"]]],
                                         radius_arcsec=radius_arcsec)


def neighbour_counts_for_files(paths: Sequence, radius_arcsec: float = 1.5,
                               **kw) -> pd.Series:
    """Neighbour counts over per-night oneoff parquet files, read in chunks.

    Only ``candid``/``ra``/``dec`` are read.  The caller is responsible for
    the blind split: pass tuning-night files only while tuning (see module
    docstring on incomplete tuning-only isolation).
    """
    from pathlib import Path

    import pyarrow.parquet as pq

    def factory():
        for p in paths:
            if Path(p).exists():  # empty nights (0 alerts) write no parquet
                yield pq.read_table(p, columns=["candid", "ra", "dec"]).to_pandas()

    return neighbour_counts_from_chunks(factory, radius_arcsec=radius_arcsec, **kw)


C2_MANIFEST = "_manifest.json"


def c2_dir(root) -> Path:
    return Path(root) / "data" / "c2"


class C2Table:
    """Per-night C2 neighbour counts written by build_c2.py (``data/c2``).

    Loads only the manifest; each night's table is read on demand, so a
    worker holds one night's counts at a time.  A night that is absent from
    the manifest (new since the last build) or whose table does not cover
    every candid is an error: C2 is never skipped or guessed.
    """

    def __init__(self, root) -> None:
        self.dir = c2_dir(root)
        path = self.dir / C2_MANIFEST
        if not path.exists():
            raise FileNotFoundError(
                f"{path} is missing: run build_c2.py (jobs.sh start c2) first; "
                "it is also absent while a rebuild is in progress")
        self.nights: dict = json.loads(path.read_text())["nights"]

    def require(self, nights: Iterable[str]) -> None:
        missing = [n for n in nights if n not in self.nights]
        if missing:
            raise SystemExit(
                f"{len(missing)} nights are not in {self.dir / C2_MANIFEST} "
                f"(first {missing[0]}): new nights arrived since build_c2.py ran; re-run it")

    def night_counts(self, night: str, candids) -> pd.Series:
        """Neighbour counts of one night's rows, indexed by candid."""
        import pyarrow.parquet as pq

        self.require([night])
        tbl = pq.read_table(self.dir / f"{night}.parquet", columns=["candid", "n_neighbours"])
        counts = pd.Series(tbl.column("n_neighbours").to_numpy(), name="neighbour_count",
                           index=tbl.column("candid").to_numpy())
        counts = counts[~counts.index.duplicated()]
        missing = ~pd.Index(np.asarray(candids)).isin(counts.index)
        if missing.any():
            raise RuntimeError(
                f"{int(missing.sum())} candids of night {night} are not in its C2 table "
                "(alerts changed since build_c2.py ran; re-run it)")
        return counts


# ---------------------------------------------------------------------------
# IRSA join
# ---------------------------------------------------------------------------

IRSA_COLUMNS = ("seeing", "infobits", "maglimit")


def join_irsa(df: pd.DataFrame, irsa: pd.DataFrame | None) -> pd.DataFrame:
    """Left-join IRSA metadata on ``pid``; canonical output columns are
    ``seeing`` (arcsec), ``infobits``, ``maglimit`` from IRSA, plus a bool
    ``irsa_matched``.  A candidate column of the same name is kept as
    ``<name>_cand`` rather than silently overwritten.  With ``irsa=None`` the
    columns are taken from ``df`` itself (synthetic/test use)."""
    out = df.copy()
    if irsa is None:
        for c in IRSA_COLUMNS:
            if c not in out.columns:
                out[c] = np.nan
        out["irsa_matched"] = pd.Series(True, index=out.index)
        return out
    keep = ["pid"] + [c for c in IRSA_COLUMNS if c in irsa.columns]
    meta = irsa[keep].drop_duplicates(subset="pid", keep="first")
    rename = {}
    for c in keep[1:]:
        if c in out.columns:
            out = out.rename(columns={c: f"{c}_cand"})
        rename[c] = c
    meta = meta.rename(columns=rename)
    out = out.merge(meta, on="pid", how="left", sort=False, validate="many_to_one")
    out["irsa_matched"] = _num(out, "infobits").notna()
    return out


# ---------------------------------------------------------------------------
# Cuts C1-C7
# ---------------------------------------------------------------------------

def _c1_mask(df: pd.DataFrame) -> pd.Series:
    return _isdiffpos_ok(df["isdiffpos"]) & (_num(df, "ndethist") == 1)


def _c2_mask(df: pd.DataFrame, neighbour_count: pd.Series | Mapping | None) -> pd.Series:
    if neighbour_count is None:
        if "neighbour_count" in df.columns:
            counts = _num(df, "neighbour_count")
        else:
            raise ValueError(
                "C2 needs per-candid neighbour counts (neighbour_counts_* pass); "
                "refusing to skip a fixed cut silently")
    elif isinstance(neighbour_count, pd.Series):
        counts = df["candid"].map(neighbour_count) if "candid" in df.columns else _num(df, "neighbour_count")
        counts = pd.to_numeric(counts, errors="coerce")
    else:  # Mapping candid -> count
        counts = pd.to_numeric(df["candid"].map(dict(neighbour_count)), errors="coerce")
    return counts == 0  # NaN (unknown / non-finite position) fails isolation


def _c3_mask(df: pd.DataFrame, thr: Thresholds) -> pd.Series:
    """Real/bogus: drb where it exists (non-NaN), else rb (Karpov & Peloton)."""
    drb = _num(df, "drb")
    rb = _num(df, "rb")
    score = drb.where(drb.notna(), rb)
    cutoff = pd.Series(thr.drb_min, index=df.index).where(drb.notna(), thr.rb_min)
    return score >= cutoff


def _c4_mask(df: pd.DataFrame, thr: Thresholds) -> pd.Series:
    return (_num(df, "nbad") == 0) & (_num(df, "mindtoedge") >= thr.mindtoedge_min)


def _seeing_px(df: pd.DataFrame) -> pd.Series:
    return _num(df, "seeing") / PIXEL_SCALE_ARCSEC


def _c5_mask(df: pd.DataFrame, thr: Thresholds, ratio_out: pd.Series) -> pd.Series:
    ratio_out[:] = _num(df, "fwhm") / _seeing_px(df)
    return (ratio_out >= thr.fwhm_lo) & (ratio_out <= thr.fwhm_hi) \
        & (_num(df, "elong") <= thr.elong_max)


def _c6_mask(df: pd.DataFrame) -> pd.Series:
    """Keep = *not* in the cosmic-ray/subtraction locus (Fink coding):
    removed iff distnr < 2 and magnr-magpsf < 1 and
    magnr-magpsf < -4*(log10(distnr)+0.2).  distnr==0 gives log10=-inf, i.e.
    RHS=+inf, so the locus test reduces to the first two conditions.
    NaN distnr/magnr/magpsf cannot be placed in the locus and passes C6."""
    d = _num(df, "distnr")
    dm = _num(df, "magnr") - _num(df, "magpsf")
    with np.errstate(divide="ignore", invalid="ignore"):
        rhs = -4.0 * (np.log10(d.where(d > 0)) + 0.2)
    in_locus = (d < 2) & (dm < 1) & (dm < rhs)
    return ~in_locus.fillna(False)


def _c7_mask(df: pd.DataFrame, thr: Thresholds) -> pd.Series:
    return _num(df, "infobits") == thr.infobits_required


def cut_masks(df: pd.DataFrame, thr: Thresholds = Thresholds(),
              neighbour_count: pd.Series | Mapping | None = None) -> dict[str, pd.Series]:
    """Boolean mask of each cut C1..C7, evaluated on ``df`` as given (the
    caller applies them sequentially; see :func:`apply_cuts` for the flow)."""
    ratio = pd.Series(np.nan, index=df.index)
    return {
        "C1": _c1_mask(df),
        "C2": _c2_mask(df, neighbour_count),
        "C3": _c3_mask(df, thr),
        "C4": _c4_mask(df, thr),
        "C5": _c5_mask(df, thr, ratio),
        "C6": _c6_mask(df),
        "C7": _c7_mask(df, thr),
    }


def apply_cuts(df: pd.DataFrame, irsa: pd.DataFrame | None = None, night: str = "",
               neighbour_count: pd.Series | Mapping | None = None,
               thr: Thresholds = Thresholds(), truncated: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Apply C1-C7 in order to one night's rows joined to IRSA on pid.

    Returns ``(survivors, cutflow)``.  Survivors keep every input column plus
    the IRSA columns, ``neighbour_count``, ``seeing_px`` and ``fwhm_ratio``.
    ``cutflow`` is long: one row per cut per filter with columns
    ``night, fid, cut, n_in, n_removed, n_out, truncated`` (plus a ``start``
    row), so counts removed by each cut are recorded per night and per
    filter.  ``truncated`` is the night's done.json flag (missing key =
    False); truncated nights are excluded from the primary analysis by the
    caller, who must filter on this column.
    """
    work = join_irsa(df, irsa)
    if neighbour_count is not None and "candid" in work.columns:
        if isinstance(neighbour_count, pd.Series):
            work["neighbour_count"] = pd.to_numeric(
                work["candid"].map(neighbour_count), errors="coerce")
        else:
            work["neighbour_count"] = pd.to_numeric(
                work["candid"].map(dict(neighbour_count)), errors="coerce")
    work["seeing_px"] = _seeing_px(work)
    ratio = pd.Series(np.nan, index=work.index)
    masks = {
        "C1": _c1_mask(work),
        "C2": _c2_mask(work, neighbour_count),
        "C3": _c3_mask(work, thr),
        "C4": _c4_mask(work, thr),
        "C5": _c5_mask(work, thr, ratio),
        "C6": _c6_mask(work),
        "C7": _c7_mask(work, thr),
    }
    work["fwhm_ratio"] = ratio

    fid = work["fid"] if "fid" in work.columns else pd.Series(np.nan, index=work.index)
    rows: list[dict] = []
    alive = pd.Series(True, index=work.index)
    for fid_val, grp_alive in [(v, alive[fid == v]) for v in pd.unique(fid)]:
        in_grp = fid == fid_val
        n = int(in_grp.sum())
        rows.append({"night": night, "fid": fid_val, "cut": "start", "truncated": truncated,
                     "n_in": n, "n_removed": 0, "n_out": n})
    for cut, mask in masks.items():
        before = alive
        after = alive & mask.fillna(False)
        for fid_val in pd.unique(fid):
            in_grp = fid == fid_val
            n_in = int((before & in_grp).sum())
            n_out = int((after & in_grp).sum())
            rows.append({"night": night, "fid": fid_val, "cut": cut, "truncated": truncated,
                         "n_in": n_in, "n_removed": n_in - n_out, "n_out": n_out})
        alive = after
    survivors = work.loc[alive].copy()
    return survivors, pd.DataFrame(rows, columns=["night", "fid", "cut", "n_in", "n_removed", "n_out", "truncated"])


# ---------------------------------------------------------------------------
# Group labels (preregistration section 4 table; labelling removes nothing)
# ---------------------------------------------------------------------------

def _str_train_mask(vals: pd.Series) -> pd.Series:
    """Bool mask from string labels: ``tracklets.label_exposures`` returns
    tracklet-id strings (``TRCK_...`` for members, ``""`` otherwise); group
    labels use ``"train"``.  Known group-label vocabularies are matched
    exactly; otherwise non-empty strings are tracklet ids."""
    s = vals.astype(str)
    present = set(s.unique())
    known = {"train", "satellite", "asteroid", "star", "unexplained", ""}
    if present <= known:
        return s == "train"
    return s.str.startswith("TRCK_") | ((s == "train") if "train" in present else False) \
        if ("TRCK_" in "".join(present) or "train" in present) else \
        (s != "") & vals.notna() & ~s.str.lower().isin({"none", "false", "nan"})


def _parse_train_mask(result, df: pd.DataFrame) -> pd.Series:
    """Coerce a ``tracklets.label_exposures`` return value to a bool mask
    aligned with ``df``.  Accepts, defensively (the tracklets API is owned by
    another module): a DataFrame with candid + a bool train/tracklet column
    or a group/label column or a tracklet-id column; a Series indexed by
    candid or positional; a positional bool/str sequence; a candid->bool
    dict.  Anything else raises -- mislabelling silently is worse than failing."""
    if isinstance(result, pd.DataFrame):
        if "candid" in result.columns and "candid" in df.columns:
            r = result.drop_duplicates(subset="candid").set_index("candid")
            for col in ("is_train", "train", "in_train", "is_tracklet", "tracklet", "in_tracklet"):
                if col in r.columns:
                    return df["candid"].map(r[col]).fillna(False).astype(bool).reset_index(drop=True)
            for col in ("group", "label"):
                if col in r.columns:
                    return (df["candid"].map(r[col]) == "train").fillna(False).reset_index(drop=True)
            for col in ("tracklet_id", "tracklet_number", "tracklet_number_id"):
                if col in r.columns:
                    vals = pd.to_numeric(r[col], errors="coerce")
                    return df["candid"].map(vals).gt(0).fillna(False).reset_index(drop=True)
            raise TypeError(f"tracklets result DataFrame has no recognised train column: {list(r.columns)}")
        for col in ("is_train", "train", "in_train", "is_tracklet", "tracklet", "in_tracklet"):
            if col in result.columns and len(result) == len(df):
                return pd.Series(result[col].to_numpy(), index=df.index).astype(bool)
        raise TypeError(f"tracklets result DataFrame columns {list(result.columns)} not recognised")
    if isinstance(result, pd.Series):
        if "candid" in df.columns and result.index.intersection(df["candid"]).size:
            mapped = df["candid"].map(result)
            if mapped.notna().all():
                vals = mapped
                return _str_train_mask(vals).fillna(False).astype(bool).reset_index(drop=True) \
                    if vals.dtype == object else vals.fillna(False).astype(bool).reset_index(drop=True)
        if len(result) == len(df):
            vals = result.reset_index(drop=True)
            return _str_train_mask(vals).astype(bool) if vals.dtype == object else vals.astype(bool)
        raise TypeError("tracklets Series does not align with input by candid or position")
    if isinstance(result, Mapping):
        vals = df["candid"].map(dict(result))
        return vals.fillna(False).astype(bool).reset_index(drop=True)
    vals = pd.Series(list(result))
    if len(vals) != len(df):
        raise TypeError("tracklets result length does not match input")
    return _str_train_mask(vals).astype(bool) if vals.dtype == object else vals.astype(bool)


def gaia_xmatch_candids(df: pd.DataFrame, thr: Thresholds = Thresholds(),
                        batch_size: int = 5000, query_func=None,
                        max_attempts: int = 3) -> set:
    """Candids with a Gaia DR3 source within the preregistered radius, via CDS
    XMatch (astroquery ``XMatch.query``, table ``vizier:I/355/gaiadr3``),
    batched.  Runs on survivors only -- call it after the cuts.  ``query_func``
    (tests) takes ``(cat1_table, max_distance_arcsec)`` and returns a table
    with a ``candid`` column (or ``id1`` = 0-based row number in the batch).
    The default path uses astropy units/tables and retries transient CDS
    failures."""
    if len(df) == 0 or "candid" not in df.columns:
        return set()
    matched: set = set()
    cols = df[["candid", "ra", "dec"]].copy()
    for start in range(0, len(cols), batch_size):
        batch = cols.iloc[start:start + batch_size]
        if query_func is not None:
            res = query_func(batch, thr.gaia_radius_arcsec)
            res_candid = list(res["candid"]) if "candid" in res else \
                [batch["candid"].iloc[int(i)] for i in res["id1"]]
            matched.update(res_candid)
            continue
        from astropy import units as u
        from astropy.table import Table
        from astroquery.xmatch import XMatch

        cat1 = Table({"ra": batch["ra"].to_numpy(float), "dec": batch["dec"].to_numpy(float),
                      "candid": batch["candid"].to_numpy()})
        last_err = None
        for attempt in range(max_attempts):
            try:
                res = XMatch.query(cat1=cat1, cat2="vizier:I/355/gaiadr3",
                                   max_distance=thr.gaia_radius_arcsec * u.arcsec,
                                   colRA1="ra", colDec1="dec", colmatch=1)
                break
            except Exception as e:  # CDS is intermittently unreachable
                last_err = e
                time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"Gaia XMatch failed after {max_attempts} attempts") from last_err
        if "candid" in res.colnames:
            matched.update(int(c) for c in res["candid"])
        elif "id1" in res.colnames:
            matched.update(int(batch["candid"].iloc[int(i)]) for i in res["id1"])
        else:
            raise RuntimeError(f"Gaia XMatch result has neither candid nor id1: {res.colnames}")
    return matched


def label_groups(df: pd.DataFrame, thr: Thresholds = Thresholds(),
                 gaia_candids: Optional[Iterable] = None,
                 do_gaia_xmatch: bool = False, gaia_batch_size: int = 5000,
                 train_frame: pd.DataFrame | None = None) -> pd.DataFrame:
    """Assign ``group`` in preregistration priority: train > satellite >
    asteroid > star > unexplained.  (Labelling removes nothing.)

    Train: ``tracklets.label_exposures`` is called when the module is
    importable (skipped silently only on ImportError), always with
    ``cuts="fink_rb"`` (Fink's production pool, rb >= 0.55; parent decision
    2026-12-22 superseding the preregistration's C1-pool rule, to be logged
    in the section-11 amendment).  Pass all C1-passing alerts of the
    exposure as ``train_frame`` in production; by default the survivors
    themselves are labelled.  Satellite: comes later (section 6) -- a
    pre-existing bool ``satellite_match`` column, if present, is honoured.
    Star: (distpsnr1 in [0, 1.5] and sgscore1 >= 0.5) or neargaia in
    [0, 1.5] (arcsec to the nearest Gaia source; sentinel -999 excluded by
    the lower bound).  The CDS Gaia XMatch is *not* part of labelling: it
    remains available via :func:`gaia_xmatch_candids` for dossiers, or here
    only if ``gaia_candids``/``do_gaia_xmatch`` are explicitly given.
    """
    out = df.copy()
    n = len(out)
    is_train = pd.Series(False, index=out.index)
    try:
        import tracklets  # src/tracklets.py, written separately
    except ImportError:
        tracklets = None
    if tracklets is not None and hasattr(tracklets, "label_exposures"):
        frame = train_frame if train_frame is not None else out
        try:
            # Fink production pool (parent decision; see docstring above).
            raw = tracklets.label_exposures(frame, cuts="fink_rb")
        except TypeError:
            raw = tracklets.label_exposures(frame)
        is_train = _parse_train_mask(raw, out) if train_frame is None \
            else _parse_train_mask(raw, frame)
        # If labelled on a larger frame, keep only candids present in out.
        if train_frame is not None:
            train_candids = set(frame.loc[pd.Series(is_train.to_numpy(), index=frame.index), "candid"]) \
                if "candid" in frame.columns else set()
            is_train = out["candid"].isin(train_candids) if "candid" in out.columns else is_train
        is_train = pd.Series(np.asarray(is_train, dtype=bool), index=out.index)

    satellite_mask = out["satellite_match"].fillna(False).astype(bool) \
        if "satellite_match" in out.columns else pd.Series(False, index=out.index)
    asteroid_alert_mask = (_num(out, "ssdistnr") >= 0) & (_num(out, "ssdistnr") <= thr.asteroid_max_ssdistnr)
    out["asteroid_alert"] = asteroid_alert_mask
    # Uniform current-catalogue label (run_astlabel.py), when present: a
    # bool ``asteroid_now`` column (nearest known object within the same
    # 10" radius at mid-exposure, today's MPC catalogue).  The alert-time
    # ssdistnr label stays available as ``asteroid_alert`` for comparison.
    asteroid_now_mask = out["asteroid_now"].fillna(False).astype(bool) \
        if "asteroid_now" in out.columns else pd.Series(False, index=out.index)
    out["asteroid_now"] = asteroid_now_mask
    asteroid_mask = asteroid_alert_mask | asteroid_now_mask
    ps1_star_mask = ((_num(out, "distpsnr1") >= 0) & (_num(out, "distpsnr1") <= thr.star_max_distpsnr1)
                     & (_num(out, "sgscore1") >= thr.star_min_sgscore1))
    neargaia = _num(out, "neargaia")
    gaia_star_mask = (neargaia >= 0) & (neargaia <= thr.star_max_neargaia)
    if do_gaia_xmatch and gaia_candids is None:
        # Optional dossier crossmatch only; only rows whose group it can
        # change need the (slow, network) XMatch.
        need = ~(is_train | satellite_mask | asteroid_mask | ps1_star_mask | gaia_star_mask)
        gaia_candids = gaia_xmatch_candids(out.loc[need], thr=thr, batch_size=gaia_batch_size)
    gaia_mask = out["candid"].isin(set(gaia_candids)) if gaia_candids is not None \
        and "candid" in out.columns else pd.Series(False, index=out.index)
    out["gaia_match"] = gaia_mask

    star_mask = gaia_mask | ps1_star_mask | gaia_star_mask
    group = np.full(n, "unexplained", dtype=object)
    for mask, name in [(star_mask, "star"), (asteroid_mask, "asteroid"),
                       (satellite_mask, "satellite"), (is_train, "train")]:
        group[np.asarray(mask, dtype=bool)] = name
    out["group"] = group
    out["is_train"] = is_train
    return out


# ---------------------------------------------------------------------------
# CLI: cut-flow over tuning nights (the only nights open before the freeze)
# ---------------------------------------------------------------------------

def _irsa_for_night(root, night: str) -> pd.DataFrame | None:
    import pyarrow.parquet as pq

    stem = f"{night[:4]}-{night[4:6]}"
    suffix = "a" if int(night[6:8]) <= 15 else "b"
    path = root / "data" / "irsa_meta" / f"{stem}-{suffix}.parquet"
    if not path.exists():
        return None
    return pq.read_table(path, columns=["pid", *IRSA_COLUMNS]).to_pandas()


def main() -> None:
    import argparse
    from pathlib import Path

    import pyarrow.parquet as pq

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", default=".", help="repo root containing data/")
    ap.add_argument("--nights", nargs="*", default=None,
                    help="nights to process (default: all finished tuning nights)")
    ap.add_argument("--out", default=None, help="cutflow CSV path (default: <root>/results/cutflow_tuning.csv)")
    ap.add_argument("--open-main", action="store_true",
                    help="allow main-sample nights (only after the preregistration freeze amendment)")
    ap.add_argument("--gaia", action="store_true", help="also run the Gaia XMatch labelling on survivors")
    args = ap.parse_args()

    import blind

    root = Path(args.root)
    alerts = root / "data" / "alerts"
    if args.nights:
        nights = sorted(args.nights)
    else:
        nights = sorted(p.parent.name for p in alerts.glob("*/done.json")
                        if blind.is_tuning(p.parent.name))
    for night in nights:
        if not blind.is_tuning(night) and not args.open_main:
            raise SystemExit(f"{night} is a main-sample night; refusing before the freeze "
                             "(pass --open-main only after the section-11 amendment)")

    # C2 pass.  WARNING: with tuning nights only this isolation is INCOMPLETE --
    # neighbours on main-sample nights are not (yet) counted.
    tuning_note = "" if args.open_main else " (tuning nights only: C2 isolation incomplete)"
    print(f"C2 neighbour pass over {len(nights)} nights{tuning_note} ...", flush=True)
    paths = [alerts / n / "oneoff.parquet" for n in nights]
    neigh = neighbour_counts_for_files(paths)

    flows, surv_counts = [], {}
    for night in nights:
        path = alerts / night / "oneoff.parquet"
        if not path.exists():  # 0-alert nights have done.json but no parquet
            print(f"{night}: empty (no oneoff.parquet), skipped", flush=True)
            surv_counts[night] = 0
            continue
        df = pq.read_table(path).to_pandas()
        irsa = _irsa_for_night(root, night)
        import json as _json
        _done = alerts / night / "done.json"
        truncated = bool(_json.loads(_done.read_text()).get("truncated", False)) if _done.exists() else False
        survivors, flow = apply_cuts(df, irsa=irsa, night=night, neighbour_count=neigh, truncated=truncated)
        if args.gaia:
            survivors = label_groups(survivors, do_gaia_xmatch=True)
        flows.append(flow)
        surv_counts[night] = len(survivors)
        print(f"{night}: in={flow[flow.cut == 'start'].n_in.sum()} "
              f"survivors={len(survivors)}", flush=True)

    out = Path(args.out) if args.out else root / "results" / "cutflow_tuning.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.concat(flows, ignore_index=True).to_csv(out, index=False)
    print(f"cutflow -> {out}; survivors per night: {surv_counts}")


if __name__ == "__main__":
    main()
