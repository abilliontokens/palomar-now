#!/usr/bin/env python
# Copyright 2021-2024 AstroLab Software
# Authors of the original code: Julien Peloton, Sergey Karpov
#
# Portions of this file are adapted from
# fink_broker/ztf/tracklet_identification.py in the Fink broker
# (https://github.com/astrolabsoftware/fink-broker), which is distributed
# under the Apache License, Version 2.0. This port was written for the
# Palomar Now study (preregistration.md section 4, "train" group).
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""Glint-train (tracklet) finder: port of Fink's ``extract_tracklet_number``.

Method (Karpov & Peloton, as implemented in Fink): for the alerts of one
exposure, form the great circle through every pair of points separated by
more than 10 arcsec; keep circles with at least 5 points within 5 arcsec
(sine of the angular distance from the circle).  Process the candidate
point sets greedily, largest first, skipping any whose unused points number
fewer than 5.  For each candidate, sort its points along the circle (proxy:
dot product with the normal of the plane through the first point and the
second point of the candidate), take the circle through the endpoints, and
refine up to 10 times: fit a quadratic to (along-track proxy, sine distance
from the endpoint circle) over the current members, keep every point within
1 arcsec of the curved model, and drop an endpoint that is separated from
the rest by more than 10/11 of the total along-track span.  Reject the
candidate if fewer than 5 points remain.  If more than 2 of its points are
already claimed by an earlier tracklet, merge it into the first such
tracklet; if 1-2 points are shared (a crossing), keep it separate and let
it overwrite the shared points' labels (Fink's unused-only claim is
commented out upstream, so the overwrite is the upstream behaviour).

Thresholds are Fink's exactly: 206265 arcsec per radian (Fink's rounded
constant, not 206264.806...), pair separation > 10", circle tolerance 5",
refine tolerance 1", 10 refinement iterations, endpoint-gap factor 10/11,
merge when > 2 points are shared, divergence floor of 3 points in the
refinement loop.

Deviations from the Fink source, all deliberate:
1. Plain numpy/pandas instead of Spark/Astropy/SkyCoord.  Unit vectors are
   built by trigonometry, identical to ``SkyCoord(...).cartesian``.
2. ``min_points`` (default 5) replaces Fink's hardcoded 5 in the candidate
   size, the unused-points size, the post-refinement rejection and the
   ``n < min_points`` early exit, so the preregistered Tier-2 rule
   (>= 3 points, preregistration.md section 9) reuses this code.  The
   refinement divergence floor (< 3 points) and the merge rule (> 2 shared
   points) stay literal, as in Fink.
3. Memory: the NxNx3 great-circle tensor is built one row (one first point)
   at a time instead of all at once; entries for the second point index
   greater than the first are zeroed exactly as Fink's ``tril`` does, so
   the candidate masks are identical.
4. The ``arccos`` argument in the endpoint-gap check is clipped to [-1, 1]
   (Fink leaves it unclipped; clipping only guards against rounding NaNs).
5. ``RankWarning`` from ``polyfit`` is suppressed (results unchanged).
6. A candidate whose endpoint circle is degenerate (zero norm, e.g.
   duplicated coordinates) is skipped; Fink would divide by zero.
7. :func:`label_exposures` de-duplicates on (jd, xpos, ypos) keeping the
   first row in input order (Spark's ``dropDuplicates`` is unordered) and
   returns a per-row Series aligned with the input index, with "" for rows
   that fail the cuts, are duplicates, or belong to no tracklet (Fink's
   output keeps only labelled rows and drops the rest entirely).
8. Julian dates are turned into the ``YYYYMMDD_HHMMSS`` string with
   ``datetime`` arithmetic from JD 2451545.0 instead of ``astropy.time.Time``
   (same UTC calendar, including astropy's millisecond rounding).
9. :func:`apply_tracklet_cuts` also accepts ``ssnamenr`` NaN/None (the UW
   alert format used here) in addition to Fink's "null" string, and
   ``isdiffpos`` True/1 in addition to "t".  NaN locus fields compare False
   and so are kept; Spark's three-valued logic would drop them.  Positive
   alerts in practice carry non-NaN distnr/magnr/magpsf.
10. Fink's production tracklets use a pool narrower than the master
   ``apply_tracklet_cuts``: measured on the 2019-11-19 tuning night,
   adding ``rb >= 0.55`` to the cuts reproduces the Fink service exactly
   (14 tracklets, 128 alerts, no differences), while the master cuts
   alone give 26 tracklets / 266 alerts.  ``label_exposures`` therefore
   offers both: ``cuts="fink"`` (master) and ``cuts="fink_rb"``
   (production pool).  The preregistered train rule (``cuts="c1"``)
   uses neither.
"""

from __future__ import annotations

import datetime as _dt
import warnings

import numpy as np
import pandas as pd
# numpy 1.x exposes RankWarning as np.RankWarning, numpy 2.x under np.exceptions.
_RANK_WARNING = getattr(np, "RankWarning", None) or np.exceptions.RankWarning
__all__ = ["find_tracklets", "label_exposures", "apply_tracklet_cuts"]

# Fink's rounded arcsec-per-radian constant, used for every tolerance below.
_ARCSEC_PER_RAD = 206265.0
_JD_EPOCH = 2451545.0  # 2000-01-01 12:00:00 (JD day start convention)
_EPOCH_DT = _dt.datetime(2000, 1, 1, 12, 0, 0)


def _jd_to_timestring(jd: float) -> str:
    """Format a Julian date (UTC scale) as YYYYMMDD_HHMMSS, as Fink does.

    Rounds to the nearest millisecond, matching astropy's ``Time``
    conversion (verified against astropy on the 2019-11-19 tuning
    night's 338 exposure dates): microsecond rounding formats a second
    early for the ~7% of ZTF exposure dates whose stored JD sits just
    below a whole second.
    """
    delta_ms = int(round((float(jd) - _JD_EPOCH) * 86400_000))
    return (_EPOCH_DT + _dt.timedelta(milliseconds=delta_ms)).strftime(
        "%Y%m%d_%H%M%S"
    )


def _unit_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Unit vectors (N, 3) for RA/Dec in degrees (SkyCoord cartesian)."""
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    cos_dec = np.cos(dec)
    return np.column_stack((cos_dec * np.cos(ra), cos_dec * np.sin(ra), np.sin(dec)))


def find_tracklets(
    ra_deg,
    dec_deg,
    min_points: int = 5,
    circle_tol_arcsec: float = 5.0,
    refine_tol_arcsec: float = 1.0,
    min_pair_sep_arcsec: float = 10.0,
) -> np.ndarray:
    """Label glint-train members among the alerts of ONE exposure.

    Parameters
    ----------
    ra_deg, dec_deg : array_like, shape (N,)
        Alert positions in degrees.
    min_points : int
        Minimum points in a tracklet (Fink: 5; Tier-2 rule: 3).
    circle_tol_arcsec : float
        Max sine-distance from a candidate great circle (Fink: 5").
    refine_tol_arcsec : float
        Max residual from the quadratic-refined trail (Fink: 1").
    min_pair_sep_arcsec : float
        Minimum pair separation defining a great circle (Fink: 10").

    Returns
    -------
    np.ndarray of int, shape (N,)
        Tracklet index per point (0, 1, 2, ... in greedy acceptance order),
        or -1 if the point belongs to no tracklet.
    """
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    if ra.ndim != 1 or dec.ndim != 1 or ra.shape != dec.shape:
        raise ValueError("ra_deg and dec_deg must be 1-D arrays of equal length")
    if min_points < 3:
        raise ValueError(
            "min_points must be >= 3 (the quadratic refinement needs 3 points)"
        )
    n = len(ra)
    labels = np.full(n, -1, dtype=np.int64)
    if n < min_points:
        return labels

    xyz = _unit_xyz(ra, dec)

    # Levi-Civita symbol, as in Fink.
    eijk = np.zeros((3, 3, 3))
    eijk[0, 1, 2] = eijk[1, 2, 0] = eijk[2, 0, 1] = 1
    eijk[0, 2, 1] = eijk[2, 1, 0] = eijk[1, 0, 2] = -1

    pair_tol = min_pair_sep_arcsec / _ARCSEC_PER_RAD
    circ_tol = circle_tol_arcsec / _ARCSEC_PER_RAD
    ref_tol = refine_tol_arcsec / _ARCSEC_PER_RAD

    # Great circles through every pair (i, v), v <= i, separated by more
    # than the pair tolerance; collect the point sets within tolerance of
    # each circle that have at least min_points points.  Fink builds the
    # full NxNx3 tensor and zeroes the strict upper triangle (tril); here
    # one row at a time is built and the same entries are zeroed.
    cidxs = []
    for i in range(n):
        circles_i = np.einsum("ijk,j,vk->vi", eijk, xyz[i], xyz, optimize=True)
        norms = np.sqrt(np.einsum("vi,vi->v", circles_i, circles_i, optimize=True))
        norms[i + 1:] = 0.0  # tril: discard pairs (i, v) with v > i
        norm_idx = norms > pair_tol
        circles_i[norms == 0, :] = 0.0
        pos = norms > 0
        circles_i[pos, :] /= norms[pos, np.newaxis]

        sindists = np.einsum("vi,ki->vk", circles_i, xyz, optimize=True)
        sin_idx = np.abs(sindists) < circ_tol
        good_idx = norm_idx[:, np.newaxis] & sin_idx
        nps = np.einsum("uv->u", good_idx.astype(np.int8), optimize=True)
        good = nps >= min_points
        if good.any():
            cidxs.append(np.packbits(sin_idx[good], axis=1))

    if len(cidxs) == 0:
        return labels

    # Unique candidate masks in lexicographic order. Packed bits (first point = highest bit)
    # compared bytewise give the order of np.unique(masks, axis=0) at 1/8 of the memory;
    # the densest exposures (N > 4,000) have millions of candidates.
    packed = np.concatenate(cidxs)
    del cidxs
    packed = np.unique(packed.view(f"V{packed.shape[1]}").ravel()).view(np.uint8).reshape(-1, packed.shape[1])
    # Sort by decreasing tracklet-candidate length (same keys as Fink's expression).
    order = np.argsort(-np.bitwise_count(packed).sum(axis=1, dtype=np.int64))

    used = np.zeros(n, dtype=bool)
    index_tracklet = 0
    for k in order:
        cidx = np.unpackbits(packed[k], count=n).astype(bool)
        # Reject tracklets mostly superseded by longer ones already claimed.
        if np.sum(cidx[~used]) < min_points:
            continue

        # Along-track proxy: dot with the normal of the plane through the
        # candidate's first point (positional order) and every point, then
        # project on the same normal formed with the candidate's second point.
        scircles = np.einsum("ijk,j,vk->vi", eijk, xyz[cidx][0], xyz, optimize=True)
        dots = np.einsum("i,vi->v", scircles[cidx][1], scircles, optimize=True)

        # Circle through the along-track endpoints of the candidate.
        aidx = np.argsort(dots[cidx])
        circle0 = np.cross(xyz[cidx][aidx[0]], xyz[cidx][aidx[-1]])
        circle0_norm = np.sqrt(np.sum(circle0 * circle0))
        if circle0_norm == 0 or not np.isfinite(circle0_norm):
            continue  # degenerate endpoint circle (deviation 6)
        circle0 /= circle0_norm
        sindists = np.dot(xyz, circle0)

        # Greedily capture points within tolerance of the quadratic-curved
        # trail; the sine distances stay relative to the endpoint circle.
        for _ in range(10):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", _RANK_WARNING)
                p = np.polyfit(dots[cidx], sindists[cidx], 2)
            model = np.polyval(p, dots)
            new_cidx = np.abs(sindists - model) < ref_tol

            if np.sum(new_cidx) > 1:
                # Exclude an endpoint separated from the rest by more than
                # 10/11 of the total span (first point checked first).
                sort_idx = np.argsort(dots[new_cidx])
                sort_ids = np.where(new_cidx)[0][sort_idx]
                pts = xyz[new_cidx][sort_idx]
                dists = np.arccos(
                    np.clip(
                        np.einsum("vi,vi->v", pts[1:, :], pts[:-1, :]), -1.0, 1.0
                    )
                )
                if dists[0] > 10 / 11 * np.sum(dists):
                    new_cidx[sort_ids[0]] = False
                elif dists[-1] > 10 / 11 * np.sum(dists):
                    new_cidx[sort_ids[-1]] = False

            if np.all(new_cidx == cidx):
                break
            else:
                # Conservatively extend/restrict to the refined point set.
                cidx = new_cidx
            if np.sum(cidx) < 3:
                break  # fit diverged

        if np.sum(cidx) < min_points:
            continue  # too short after refinement: reject

        merge_label = None
        if np.sum(cidx & used) > 2:
            # >2 common points with an existing trail: merge into the first
            # such tracklet (first shared point in positional order).
            merge_label = labels[cidx & used][0]
        # 1-2 shared points: a crossing tracklet, kept separate below.

        used[cidx] = True
        if merge_label is not None:
            labels[cidx] = merge_label
        else:
            labels[cidx] = index_tracklet
            index_tracklet += 1

    return labels


def _isdiffpos_mask(df: pd.DataFrame) -> pd.Series:
    vals = df["isdiffpos"]
    return (vals == "t") | (vals == True)  # noqa: E712 - accepts t/True/1


def apply_tracklet_cuts(df: pd.DataFrame) -> pd.Series:
    """Boolean mask of Fink's ``apply_tracklet_cuts`` on a flat alert frame.

    Keeps rows with ``ssnamenr`` null ("null" or NaN), ``ndethist == 1`` and
    ``isdiffpos`` positive, outside the Karpov & Peloton locus
    (``distnr < 2`` and ``magnr - magpsf < 1`` and
    ``magnr - magpsf < -4 * (log10(distnr) + 0.2)`` removes).
    """
    idx = df["ssnamenr"].isna() | (df["ssnamenr"] == "null")
    idx &= df["ndethist"] == 1
    idx &= _isdiffpos_mask(df)

    distnr = df["distnr"].to_numpy(dtype=np.float64)
    dm = df["magnr"].to_numpy(dtype=np.float64) - df["magpsf"].to_numpy(
        dtype=np.float64
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        shiftlog = np.log10(distnr) + 0.2
    nidx = (dm < 1.0) & (dm < (-4 * shiftlog)) & (distnr < 2)
    return (idx & ~pd.Series(nidx, index=df.index)).fillna(False)


def _cut_mask(df: pd.DataFrame, cuts: str | None) -> np.ndarray:
    if cuts is None or cuts == "none":
        return np.ones(len(df), dtype=bool)
    if cuts == "c1":
        # Preregistration section 4 "train" rule: all C1-passing alerts
        # (ndethist == 1, positive subtraction) of the exposure.
        return ((df["ndethist"] == 1) & _isdiffpos_mask(df)).fillna(False).to_numpy()
    if cuts == "fink":
        return apply_tracklet_cuts(df).to_numpy(dtype=bool)
    if cuts == "fink_rb":
        # Fink's production pool: the cuts above plus rb >= 0.55 (measured
        # on the 2019-11-19 tuning night: reproduces the Fink service
        # tracklets exactly; see module docstring, deviation 10).
        return (
            (apply_tracklet_cuts(df) & (df["rb"] >= 0.55)).fillna(False).to_numpy()
        )
    raise ValueError(f"unknown cuts={cuts!r}; expected 'fink', 'fink_rb', 'c1' or None")


def label_exposures(
    df: pd.DataFrame,
    min_points: int = 5,
    cuts: str | None = "fink",
    circle_tol_arcsec: float = 5.0,
    refine_tol_arcsec: float = 1.0,
    min_pair_sep_arcsec: float = 10.0,
) -> pd.Series:
    """Per-row Fink tracklet IDs for a flat alert DataFrame.

    Mirrors Fink's ``add_tracklet_information``: apply the cuts, drop
    duplicates on (jd, xpos, ypos), group by ``jd`` (exposure start) and run
    :func:`find_tracklets` per exposure.  ``cuts="fink"`` is Fink's
    ``apply_tracklet_cuts``; ``cuts="fink_rb"`` adds ``rb >= 0.55``, the
    production-pool restriction measured against the Fink service;
    ``cuts="c1"`` keeps only C1 (``ndethist == 1`` and positive) as the
    preregistered train rule prescribes; ``cuts=None`` keeps every row.

    Returns
    -------
    pd.Series of str, aligned with ``df.index``
        ``TRCK_<YYYYMMDD_HHMMSS>_<NN>`` (UTC exposure-start time,
        zero-padded as in Fink) for tracklet members, "" otherwise
        (cut-failing rows, duplicates and non-members included).
    """
    for col in ("jd", "ra", "dec", "xpos", "ypos"):
        if col not in df.columns:
            raise KeyError(f"label_exposures requires column {col!r}")
    out = np.full(len(df), "", dtype=object)
    mask = _cut_mask(df, cuts)

    cand = df.loc[mask, ["jd", "xpos", "ypos", "ra", "dec"]].copy()
    cand["_pos"] = np.flatnonzero(mask)
    cand = cand.drop_duplicates(subset=["jd", "xpos", "ypos"], keep="first")

    for jd_val, group in cand.groupby("jd", sort=False):
        labs = find_tracklets(
            group["ra"].to_numpy(dtype=np.float64),
            group["dec"].to_numpy(dtype=np.float64),
            min_points=min_points,
            circle_tol_arcsec=circle_tol_arcsec,
            refine_tol_arcsec=refine_tol_arcsec,
            min_pair_sep_arcsec=min_pair_sep_arcsec,
        )
        if not np.any(labs >= 0):
            continue
        time_str = _jd_to_timestring(float(jd_val))
        names = {
            lab: f"TRCK_{time_str}_{lab:02d}" for lab in np.unique(labs[labs >= 0])
        }
        for pos, lab in zip(group["_pos"].to_numpy(), labs):
            if lab >= 0:
                out[pos] = names[lab]
    return pd.Series(out, index=df.index, dtype=object)
