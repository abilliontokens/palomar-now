"""Uncatalogued moving-object (``mover'') labelling of one-off flashes.

Problem (see docs/movers.md): asteroids cluster near the ecliptic and
brighten near opposition -- exactly where the GEO Earth shadow sits (the
anti-solar point).  Uncatalogued asteroids appear as single detections
(each ZTF visit is a new position, packet ``ndethist == 1``) and land in
the ``unexplained`` group, producing an in-shadow *excess* that can mask
a glint deficit and fill Q3 with false candidates.  This module labels
one-off flashes that probably are uncatalogued moving Solar System
objects, so they can be separated (not deleted) before the freeze.

Method, per night (bounded memory: only one night is ever held):

* Build the node set = target flashes (normally the C1-C7 survivors)
  union an optional partner pool (normally all loose one-off detections
  of the night, any filter/field/quadrant).  Partner rows whose
  ``candid`` is already a target are dropped (same detection).
* Candidate pairs: KD-tree on 3-D unit vectors; every node pair within
  ``rate_max * night_span`` (chord radius) is kept only if the implied
  linear rate ``sep / |dt|`` lies in ``[rate_min, rate_max]`` deg/day,
  ``|dt| >= min_separation``, and ``|dmag| <= mag_tol``.  A target with
  any kept partner is a **pair**.
* Tracklets: triangles in the kept-pair graph (3 epochs, pairwise
  compatible) whose tangent-plane positions fit a straight line in time
  with max residual <= ``tracklet_resid_arcsec`` and fitted rate in
  bounds.  All 3 nodes of a passing triangle are **tracklets** (the
  stronger label).  Same-exposure detections cannot slip in: epochs must
  be separated by >= ``min_separation`` (15 min by default), which also
  keeps Fink glint trains (``jd`` identical within an exposure) out.

Thresholds (defaults below) are calibrated on tuning nights only; the
evidence for each number is in docs/movers.md.  Nothing here reads the
main sample: the caller supplies one night at a time and asserts, where
it matters, that the night is a tuning night (``blind.is_tuning``).

Scaling: per-night KD-trees and vectorised pair filtering.  The graph
is sparse (mean pair-degree ~ a few), memory is O(nodes + kept pairs)
of one night, and a night of ~16k survivors against ~40k loose partners
labels in a few seconds (docs/movers.md), i.e. hours for the full
~60M-flash survey single-processed, trivially parallel over nights.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

__all__ = [
    "MoverParams",
    "label_movers",
    "ecliptic_latitude_deg",
    "local_density_deg2",
    "known_pair_rates",
    "shuffled_positions",
    "rotated_ra",
]

ARCSEC_PER_DEG = 3600.0
_MINUTES_PER_DAY = 1440.0


@dataclass(frozen=True)
class MoverParams:
    """Linking thresholds.  Defaults are the frozen calibration values
    justified in docs/movers.md (tuning nights only)."""

    # Linear-motion rate window, deg/day.  Lower bound: below this a
    # 15-min separation moves <0.2 arcsec (inside astrometric noise), so
    # slower objects are indistinguishable from stationary sources on
    # one night.  Upper bound: 99.9th-percentile-plus of the measured
    # known-asteroid same-night rate distribution (docs/movers.md);
    # faster movers on one night are satellite glints/trains, not SSOs.
    rate_min_deg_day: float = 0.005
    rate_max_deg_day: float = 3.0
    # Minimum epoch separation for a pair (and between any two epochs of
    # a tracklet).  15 min: long enough that a 0.005-3 deg/day mover has
    # moved measurably at the fast end and that the two epochs are
    # certainly different exposures.
    min_separation_min: float = 15.0
    # Magnitude tolerance between linked detections (any filter pair).
    # Set from the measured same-object same-night |dmag| distribution
    # (rotation + g/r colour), see docs/movers.md.
    mag_tol: float = 1.5
    # Max residual of a 3-epoch linear (tangent-plane) fit, arcsec.
    # Set from the measured residuals of known-asteroid triples.
    tracklet_resid_arcsec: float = 3.0
    # If a magnitude is missing on either side the pair is rejected
    # unless this is set (then |dmag| is treated as 0).  Default strict.
    allow_missing_mag: bool = False


# ---------------------------------------------------------------------------
# Small sky helpers
# ---------------------------------------------------------------------------

def _unit_vectors(ra_deg, dec_deg):
    ra, dec = np.deg2rad(np.asarray(ra_deg, float)), np.deg2rad(np.asarray(dec_deg, float))
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


_EPS_DEG = 23.4392811  # J2000 obliquity


def ecliptic_latitude_deg(ra_deg, dec_deg):
    """Ecliptic latitude of ICRS directions (deg), J2000 obliquity.

    beta = asin(sin dec cos eps - cos dec sin ra sin eps) (with the
    conventional sign: ecliptic north = +beta).
    """
    ra, dec = np.deg2rad(np.asarray(ra_deg, float)), np.deg2rad(np.asarray(dec_deg, float))
    eps = np.deg2rad(_EPS_DEG)
    s = np.sin(dec) * np.cos(eps) - np.cos(dec) * np.sin(ra) * np.sin(eps)
    return np.degrees(np.arcsin(np.clip(s, -1.0, 1.0)))


def local_density_deg2(ra_deg, dec_deg, k: int = 20):
    """Local one-off density (per deg^2) from the k-th nearest neighbour.

    density = k / (pi * r_k^2) with r_k the angular distance to the k-th
    nearest *other* detection of the same night.  Used only to stratify
    false-pair rates; not part of the labelling itself.
    """
    ra, dec = np.asarray(ra_deg, float), np.asarray(dec_deg, float)
    n = len(ra)
    if n < 2:
        return np.full(n, np.nan)
    kk = int(min(k, n - 1))
    tree = cKDTree(_unit_vectors(ra, dec))
    chord, _ = tree.query(_unit_vectors(ra, dec), k=kk + 1, workers=1)
    rk = chord[:, -1]  # last column: k-th neighbour (self is column 0)
    ang_deg = np.degrees(2.0 * np.arcsin(np.clip(rk / 2.0, 0.0, 1.0)))
    with np.errstate(divide="ignore", invalid="ignore"):
        dens = kk / (np.pi * ang_deg ** 2)
    return np.where(ang_deg > 0, dens, np.inf)


# ---------------------------------------------------------------------------
# Known-asteroid rates (threshold justification, not labelling)
# ---------------------------------------------------------------------------

def known_pair_rates(df: pd.DataFrame, ssdist_max_arcsec: float = 1.0) -> pd.DataFrame:
    """Same-night rates between consecutive detections of the same
    catalogued object (``ssnamenr``), from a loose one-off pool.

    Rows used: ``0 <= ssdistnr < ssdist_max_arcsec``, ``ssnamenr`` set
    and not the string ``"null"``, finite position/time, ``dt > 0``.
    ``night`` column is used when present (grouping), else the whole
    frame is treated as one night.  Returns one row per consecutive pair
    with columns night, ssnamenr, dt_h, sep_deg, rate_deg_day.
    """
    need = ["ra", "dec", "jd", "ssnamenr"]
    if not all(c in df.columns for c in need) or "ssdistnr" not in df.columns:
        return pd.DataFrame(columns=["night", "ssnamenr", "dt_h", "sep_deg", "rate_deg_day"])
    d = df.copy()
    d["_ssd"] = pd.to_numeric(d["ssdistnr"], errors="coerce")
    name = d["ssnamenr"].astype(str)
    d = d[(d["_ssd"] >= 0) & (d["_ssd"] < ssdist_max_arcsec)
          & name.notna() & ~name.isin({"null", "None", "nan", ""})]
    for c in ("ra", "dec", "jd"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d[np.isfinite(d["ra"]) & np.isfinite(d["dec"]) & np.isfinite(d["jd"])]
    if "night" not in d.columns:
        d["night"] = "all"
    d = d.sort_values(["night", "ssnamenr", "jd"], kind="mergesort")
    g = d.groupby(["night", "ssnamenr"], sort=False)
    prev_jd = g["jd"].shift()
    prev_ra, prev_dec = g["ra"].shift(), g["dec"].shift()
    dt = (d["jd"] - prev_jd).to_numpy(float)
    u = _unit_vectors(d["ra"].to_numpy(float), d["dec"].to_numpy(float))
    up = _unit_vectors(prev_ra.to_numpy(float), prev_dec.to_numpy(float))
    dot = np.clip(np.einsum("ij,ij->i", u, up), -1.0, 1.0)
    sep_deg = np.degrees(np.arccos(dot))
    out = pd.DataFrame({
        "night": d["night"].to_numpy(), "ssnamenr": d["ssnamenr"].to_numpy(),
        "dt_h": dt * 24.0, "sep_deg": sep_deg,
        "rate_deg_day": np.where(dt > 0, sep_deg / np.where(dt > 0, dt, 1.0), np.nan),
    })
    return out[np.isfinite(out["rate_deg_day"]) & (out["dt_h"] > 0)].reset_index(drop=True)


# ---------------------------------------------------------------------------
# Null helpers (calibration only; never used for labelling)
# ---------------------------------------------------------------------------

def shuffled_positions(df: pd.DataFrame, rng) -> pd.DataFrame:
    """Copy with (ra, dec) jointly permuted among rows: same marginal
    positions/times/mags, destroyed object association.

    Caution (measured on tuning nights, docs/movers.md): for ZTF-like
    cadence this is NOT a valid false-pair null on its own.  Permuting
    positions against times breaks the position/time correlation of
    exposures (same-exposure neighbours, which can never pair because
    dt ~ 0, acquire cross-exposure times), inflating kept pairs ~100x
    on a dense night.  Use ``rotated_ra`` or a different-night partner
    pool with times aligned to the target night instead; both keep
    partner (position, time, mag) triples intact.
    """
    out = df.copy()
    perm = rng.permutation(len(out))
    out["ra"] = np.asarray(out["ra"])[perm]
    out["dec"] = np.asarray(out["dec"])[perm]
    return out


def rotated_ra(df: pd.DataFrame, deg: float) -> pd.DataFrame:
    """Copy with RA rotated by ``deg`` (mod 360), times unchanged."""
    out = df.copy()
    out["ra"] = (np.asarray(out["ra"], float) + float(deg)) % 360.0
    return out


# ---------------------------------------------------------------------------
# Labelling
# ---------------------------------------------------------------------------

def _tangent_coords_deg(units: np.ndarray, centre: np.ndarray):
    """Gnomonic (xi, eta) in degrees about unit ``centre`` for rows of units."""
    ra_c = np.arctan2(centre[1], centre[0])
    dec_c = np.arcsin(np.clip(centre[2], -1.0, 1.0))
    east = np.array([-np.sin(ra_c), np.cos(ra_c), 0.0])
    north = np.array([-np.sin(dec_c) * np.cos(ra_c), -np.sin(dec_c) * np.sin(ra_c),
                      np.cos(dec_c)])
    denom = units @ centre
    xi = np.degrees((units @ east) / denom)
    eta = np.degrees((units @ north) / denom)
    return xi, eta


def _triangle_fit(units3, times3):
    """Linear-in-time fit of 3 tangent-plane positions.

    Returns (rate_deg_day, max_resid_arcsec) or (nan, inf) if degenerate.
    """
    centre = units3.sum(axis=0)
    n = np.linalg.norm(centre)
    if n == 0 or not np.all(np.isfinite(times3)):
        return np.nan, np.inf
    centre = centre / n
    xi, eta = _tangent_coords_deg(units3, centre)
    t = times3 - times3.mean()
    denom = float(t @ t)
    if denom <= 0:
        return np.nan, np.inf
    vx = float(t @ xi) / denom
    vy = float(t @ eta) / denom
    # centred model: pos = mean_pos + v * (t - mean_t)
    rx = xi - (xi.mean() + vx * (times3 - times3.mean()))
    ry = eta - (eta.mean() + vy * (times3 - times3.mean()))
    resid = np.hypot(rx, ry) * ARCSEC_PER_DEG
    return float(np.hypot(vx, vy)), float(resid.max())


def label_movers(targets: pd.DataFrame, partners: pd.DataFrame | None = None,
                 params: MoverParams = MoverParams()) -> pd.DataFrame:
    """Label each row of ``targets`` (one night) as mover pair/tracklet.

    ``targets`` needs columns candid, ra, dec, jd, magpsf (``pid``/``fid``
    optional).  ``partners`` defaults to ``targets`` itself; when given
    (e.g. all loose one-offs of the night) rows whose candid is already a
    target are not duplicated.  Returns a copy of ``targets`` with:

    mover_label         '' / 'pair' / 'tracklet'
    mover_n_partners    kept-pair partners of this target (0 if none)
    mover_n_epochs      epochs in the best link (2 for pair, 3 tracklet)
    mover_rate_deg_day  rate of the best link (deg/day); NaN if unlinked
    mover_dt_h          epoch span of the best link, hours
    mover_partner_candids  comma-joined candids of the best link's other
                           epochs ('' if unlinked)
    mover_resid_arcsec  max linear-fit residual of the best tracklet
    """
    p = params
    out = targets.copy()
    n_t = len(out)
    out["mover_label"] = ""
    out["mover_n_partners"] = 0
    out["mover_n_epochs"] = 0
    out["mover_rate_deg_day"] = np.nan
    out["mover_dt_h"] = np.nan
    out["mover_partner_candids"] = ""
    out["mover_resid_arcsec"] = np.nan
    if n_t == 0:
        return out

    cols = ["candid", "ra", "dec", "jd", "magpsf"]
    # unified node set: targets first (indices 0..n_t-1), then extra partners
    if partners is None:
        nodes = out[cols].reset_index(drop=True)
    else:
        tcan = set(out["candid"].tolist()) if "candid" in out.columns else set()
        extra = partners.loc[~partners["candid"].isin(tcan)] if "candid" in partners.columns \
            else partners
        nodes = pd.concat([out[cols], extra[cols]], ignore_index=True) \
            if len(extra) else out[cols].reset_index(drop=True)
    ra = pd.to_numeric(nodes["ra"], errors="coerce").to_numpy(float)
    dec = pd.to_numeric(nodes["dec"], errors="coerce").to_numpy(float)
    jd = pd.to_numeric(nodes["jd"], errors="coerce").to_numpy(float)
    mag = pd.to_numeric(nodes["magpsf"], errors="coerce").to_numpy(float)
    candid = nodes["candid"].to_numpy()
    ok = np.isfinite(ra) & np.isfinite(dec) & np.isfinite(jd)
    if ok.sum() < 2:
        return out
    units = _unit_vectors(np.where(ok, ra, 0.0), np.where(ok, dec, 0.0))

    min_sep_d = p.min_separation_min / _MINUTES_PER_DAY
    jd_ok = jd[ok]
    span_d = float(jd_ok.max() - jd_ok.min()) if len(jd_ok) else 0.0
    if span_d < min_sep_d:
        return out
    max_sep_deg = p.rate_max_deg_day * span_d
    chord_r = 2.0 * np.sin(np.deg2rad(min(max_sep_deg, 180.0)) / 2.0)
    tree = cKDTree(units[ok])
    ok_idx = np.flatnonzero(ok)
    pairs_ok = tree.query_pairs(chord_r, output_type="ndarray")
    if len(pairs_ok) == 0:
        return out
    # integer codes for candid so the != test is a fast int compare, and
    # pid per node for the same-exposure guard (NaN where unavailable)
    cand_codes, _ = pd.factorize(candid)
    pid_nodes = None
    if "pid" in targets.columns and (partners is None or "pid" in partners.columns):
        pid_t = pd.to_numeric(out["pid"], errors="coerce").to_numpy(float) \
            if "pid" in out.columns else np.full(n_t, np.nan)
        if partners is None:
            pid_nodes = pid_t
        else:
            tcan = set(out["candid"].tolist())
            extra_pid = pd.to_numeric(partners.loc[~partners["candid"].isin(tcan), "pid"],
                                      errors="coerce").to_numpy(float) \
                if "pid" in partners.columns else np.empty(0)
            pid_nodes = np.concatenate([pid_t, extra_pid]) if len(extra_pid) else pid_t
            if len(pid_nodes) != len(nodes):
                pid_nodes = np.full(len(nodes), np.nan)
    # Chunked filtering: the candidate-pair list of a dense night can be
    # tens of millions, so temporaries stay bounded by one chunk while
    # only kept pairs (sparse) are accumulated.
    kept_i, kept_j, kept_dt, kept_rate, kept_dmag = [], [], [], [], []
    for lo in range(0, len(pairs_ok), 1_000_000):
        pr = pairs_ok[lo:lo + 1_000_000]
        ci, cj = ok_idx[pr[:, 0]], ok_idx[pr[:, 1]]
        cdt = np.abs(jd[ci] - jd[cj])
        dot = np.clip(np.einsum("ij,ij->i", units[ci], units[cj]), -1.0, 1.0)
        chord = np.sqrt(np.maximum(2.0 - 2.0 * dot, 0.0))
        sep_deg = np.degrees(2.0 * np.arcsin(np.clip(chord / 2.0, 0.0, 1.0)))
        with np.errstate(divide="ignore", invalid="ignore"):
            rate = np.where(cdt > 0, sep_deg / np.where(cdt > 0, cdt, 1.0), np.inf)
        dmag = np.abs(mag[ci] - mag[cj])
        if p.allow_missing_mag:
            dmag = np.where(np.isfinite(dmag), dmag, 0.0)
        keep = (cdt >= min_sep_d) & (rate >= p.rate_min_deg_day) \
            & (rate <= p.rate_max_deg_day) & (dmag <= p.mag_tol) \
            & (cand_codes[ci] != cand_codes[cj])
        if pid_nodes is not None:
            # same exposure cannot satisfy dt>=15min for 30 s ZTF
            # exposures, but guard explicitly when pid is available
            same_pid = np.isfinite(pid_nodes[ci]) & np.isfinite(pid_nodes[cj]) \
                & (pid_nodes[ci] == pid_nodes[cj])
            keep &= ~same_pid
        if keep.any():
            kept_i.append(ci[keep]); kept_j.append(cj[keep])
            kept_dt.append(cdt[keep]); kept_rate.append(rate[keep])
            kept_dmag.append(dmag[keep])
    del pairs_ok
    if not kept_i:
        return out
    i = np.concatenate(kept_i); j = np.concatenate(kept_j)
    dt = np.concatenate(kept_dt); rate = np.concatenate(kept_rate)
    dmag = np.concatenate(kept_dmag)

    # adjacency (node index -> set of partner node indices), kept pairs only
    adj: dict[int, set[int]] = {}
    for a, b in zip(i.tolist(), j.tolist()):
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)

    # --- best pair per target: max dt, then min |dmag| -----------------------
    # edges incident to target nodes
    best_pair: dict[int, tuple] = {}
    # iterate kept edges once; record candidate tuple per endpoint
    for a, b, dtt, rt, dm in zip(i.tolist(), j.tolist(), dt.tolist(), rate.tolist(),
                                 dmag.tolist()):
        for node, other in ((a, b), (b, a)):
            if node < n_t:
                key = (dtt, -dm)
                cur = best_pair.get(node)
                if cur is None or key > cur[0]:
                    best_pair[node] = (key, other, rt, dtt)

    # --- tracklets: triangles in the pair graph + linear-fit test ----------
    best_tri: dict[int, tuple] = {}  # node -> (score_tuple, others, rate, span_d, resid)
    resid_tol = p.tracklet_resid_arcsec
    # iterate edges i<j, common neighbours k>j to visit each triangle once
    seen_tri: set[tuple[int, int, int]] = set()
    for a, b in zip(i.tolist(), j.tolist()):
        lo, hi = (a, b) if a < b else (b, a)
        if lo >= n_t:  # targets come first: no target in this triangle
            continue
        common = adj.get(lo, set()) & adj.get(hi, set())
        for c in common:
            if c <= hi:
                continue
            tri = (lo, hi, c)
            if tri in seen_tri:
                continue
            seen_tri.add(tri)
            idx = np.array(tri)
            tt = jd[idx]
            # pairwise epoch separation (sorted times)
            ts = np.sort(tt)
            if np.min(np.diff(ts)) < min_sep_d:
                continue
            rt_fit, resid = _triangle_fit(units[idx], tt)
            if not np.isfinite(rt_fit) or resid > resid_tol:
                continue
            if not (p.rate_min_deg_day <= rt_fit <= p.rate_max_deg_day):
                continue
            span = float(ts[-1] - ts[0])
            # prefer largest span, then smallest residual
            score = (span, -resid)
            for node in tri:
                if node < n_t:
                    cur = best_tri.get(node)
                    if cur is None or score > cur[0]:
                        others = tuple(x for x in tri if x != node)
                        best_tri[node] = (score, others, rt_fit, span, resid)

    # --- write output ---------------------------------------------------------
    labels = np.full(n_t, "", dtype=object)
    npart = np.zeros(n_t, dtype=int)
    for node, s in adj.items():
        if node < n_t:
            npart[node] = len([x for x in s if targets["candid"].iat[node] != candid[x]]) \
                if "candid" in targets.columns else len(s)
    nep = np.zeros(n_t, dtype=int)
    brate = np.full(n_t, np.nan)
    bdt_h = np.full(n_t, np.nan)
    bresid = np.full(n_t, np.nan)
    bcand = np.full(n_t, "", dtype=object)
    for node, (_key, other, rt, dtt) in best_pair.items():
        labels[node] = "pair"
        nep[node] = 2
        brate[node] = rt
        bdt_h[node] = dtt * 24.0
        bcand[node] = str(candid[other])
    for node, (_score, others, rt_fit, span, resid) in best_tri.items():
        labels[node] = "tracklet"
        nep[node] = 3
        brate[node] = rt_fit
        bdt_h[node] = span * 24.0
        bresid[node] = resid
        order = sorted(others, key=lambda x: jd[x])
        bcand[node] = ",".join(str(candid[x]) for x in order)
    out["mover_label"] = labels
    out["mover_n_partners"] = npart
    out["mover_n_epochs"] = nep
    out["mover_rate_deg_day"] = brate
    out["mover_dt_h"] = bdt_h
    out["mover_partner_candids"] = bcand
    out["mover_resid_arcsec"] = bresid
    return out
