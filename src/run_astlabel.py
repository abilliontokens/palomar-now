"""Uniform current-catalogue asteroid labelling of C1-C7 survivors.

Re-labels every survivor on tuning nights against *today's* MPC catalogue
(numbered + unnumbered asteroids from MPCORB, plus comets), instead of the
alert-time ``ssdistnr`` field (which uses the catalogue of the alert date).
The new boolean label is ``asteroid_now``: the nearest known Solar System
object is within ``--match-radius-arcsec`` (default 10") of the survivor at
mid-exposure.  The old alert-time label is kept as ``asteroid_alert``
(``0 <= ssdistnr <= 10"``) for comparison; see ``cuts.label_groups``.

Method
------
1.  Catalogue: ``kete.mpc.fetch_known_orbit_data`` (MPCORB extended JSON)
    plus ``fetch_known_comet_orbit_data``, downloaded once and cached as a
    parquet with the download date and counts in a JSON sidecar
    (``--prepare-catalogue``).  Osculating elements are converted to states
    with ``kete.conversion.table_to_states``.
2.  Reference states: the full catalogue is propagated with
    ``kete.propagation.propagate_n_body`` from the catalogue epoch to a grid
    of reference epochs (every ``--ref-step-days``, default 91 d) covering
    the selected nights, chunk by chunk.  This matters: two-body propagation
    from the 2026 catalogue epoch back to 2019 disagrees with n-body by a
    median ~900" (measured on a 20k-object sample), so a two-body
    preselection from the catalogue epoch would need degree-scale radii.
    From a reference epoch <=45 d away the two-body preselection is exact
    enough (see docs/asteroid_relabel.md).
3.  Per night: survivors are grouped by exposure (``jd`` start + per-pid
    ``exptime``/2 from IRSA = mid-exposure).  Survivors are binned to
    ``--bin-hours`` (default 1 h) bins; all catalogue objects are
    two-body propagated (vectorised universal-variable Kepler, verified
    against ``kete.propagation.propagate_two_body``) from the nearest
    reference epoch to the bin centre, converted to topocentric
    (MPC code 675, Palomar) equatorial unit vectors, and indexed in a
    KD-tree.  Objects within ``--preselect-deg`` (default 0.30 deg) of a
    survivor at the bin centre are candidates.
4.  Per exposure, candidate objects only are propagated exactly with
    ``kete.propagation.propagate_n_body`` from the reference epoch to the
    exposure mid-time.  Light-travel time is applied by back-propagating
    each object's mid-time state by ``dist/c`` along its velocity
    (error << 1 mas for the light-times and accelerations involved).
    Topocentric equatorial separations, the HG-system V magnitude
    (Bowell formula, checked against ``kete.flux.hg_apparent_mag``), the
    sky rate and the observer/object distances are computed for the
    nearest candidate.  No positional uncertainty is published with the
    MPCORB elements fetched via kete, so ``ast_pos_uncertainty_arcsec``
    is NaN (documented, not invented).

Output: ``<root>/results/astlabels/<night>.parquet``, one row per C1-C7
survivor (same survivor definition as run_satlabel.py), resumable.
Columns: candid, jd, pid, jd_mid, asteroid_now, asteroid_alert,
ast_desig, ast_offset_arcsec, ast_vmag, ast_rate_deg_day, ast_dist_au,
ast_sun_dist_au, ast_h_mag, ast_g_phase, ast_discovery_year (proxy parsed
from the provisional/comet designation; NaN for numbered objects),
ast_numbered, ast_pos_uncertainty_arcsec, ssdistnr, ssnamenr, magpsf.

Blind rule: tuning nights only unless --open-main (the labelling code is
night-agnostic and can later run on all nights unchanged).

Usage (server)::

    nice -n 15 ionice -c3 .venv/bin/python src/run_astlabel.py --prepare-catalogue
    nice -n 15 ionice -c3 .venv/bin/python src/run_astlabel.py --build-refs --workers 8
    OMP_NUM_THREADS=1 nice -n 15 ionice -c3 .venv/bin/python src/run_astlabel.py --workers 8
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

import blind  # noqa: E402
import cuts  # noqa: E402

MU_SUN = 0.00029591220828559115  # AU^3/day^2 (Gaussian constant squared)
C_AU_DAY = 173.14463267424034  # speed of light, AU/day
OBLIQUITY_RAD = np.radians(23.4392911)  # J2000 obliquity
OBSERVER_CODE = "675"  # Palomar Mountain (MPC)
MATCH_RADIUS_DEFAULT = 10.0  # arcsec (preregistered asteroid radius)

# ---------------------------------------------------------------------------
# Pure-numpy helpers (unit-tested without kete / network)
# ---------------------------------------------------------------------------


def jd_from_ymd(year: int, month: int, day: int) -> float:
    """Julian date (at noon) for a Gregorian calendar date."""
    a = (14 - month) // 12
    y = year + 4800 - a
    m = month + 12 * a - 3
    jdn = (day + (153 * m + 2) // 5 + 365 * y + y // 4 - y // 100 + y // 400
           - 32045)
    return float(jdn) - 0.5  # JDN begins at noon; JD at 00:00 is JDN - 0.5


def night_jd_range(night: str) -> tuple[float, float]:
    """[start, end] JD covered by a YYYYMMDD night (UTC date)."""
    y, m, d = int(night[:4]), int(night[4:6]), int(night[6:8])
    start = jd_from_ymd(y, m, d)
    return start, start + 1.0


def reference_epochs(nights: list[str], step_days: float = 91.0) -> list[float]:
    """Reference-epoch grid (multiples of step_days) covering the nights."""
    lo = min(night_jd_range(n)[0] for n in nights) - 1.0
    hi = max(night_jd_range(n)[1] for n in nights) + 1.0
    first = np.floor(lo / step_days) * step_days
    epochs = []
    e = first
    while e <= hi + step_days:  # one extra epoch past the end: nearest-ref distance stays <= step/2
        epochs.append(float(e))
        e += step_days
    return epochs


def ecliptic_to_equatorial(vec: np.ndarray) -> np.ndarray:
    """Rotate ecliptic J2000 vectors (..., 3) to equatorial J2000."""
    v = np.asarray(vec, dtype=float)
    ce, se = np.cos(OBLIQUITY_RAD), np.sin(OBLIQUITY_RAD)
    out = np.empty_like(v)
    out[..., 0] = v[..., 0]
    out[..., 1] = ce * v[..., 1] - se * v[..., 2]
    out[..., 2] = se * v[..., 1] + ce * v[..., 2]
    return out


def radec_to_unit(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.radians(np.asarray(ra_deg, dtype=float))
    dec = np.radians(np.asarray(dec_deg, dtype=float))
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra),
                     np.sin(dec)], axis=-1)


def angsep_arcsec(u1: np.ndarray, u2: np.ndarray) -> np.ndarray:
    """Angular separation in arcsec between unit-vector rows."""
    cosang = np.einsum("...i,...i->...", np.asarray(u1, float), np.asarray(u2, float))
    return np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0))) * 3600.0


def _stumpff(psi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Stumpff functions c2(psi), c3(psi), vectorised."""
    psi = np.asarray(psi, dtype=float)
    c2 = np.empty_like(psi)
    c3 = np.empty_like(psi)
    small = np.abs(psi) < 1e-3
    pos = psi >= 1e-3
    neg = psi <= -1e-3
    if np.any(small):
        p = psi[small]
        c2[small] = 0.5 - p / 24.0 + p**2 / 720.0 - p**3 / 40320.0
        c3[small] = 1.0 / 6.0 - p / 120.0 + p**2 / 5040.0 - p**3 / 362880.0
    if np.any(pos):
        s = np.sqrt(psi[pos])
        c2[pos] = (1.0 - np.cos(s)) / psi[pos]
        c3[pos] = (s - np.sin(s)) / s**3
    if np.any(neg):
        s = np.sqrt(-psi[neg])
        c2[neg] = (np.cosh(s) - 1.0) / (-psi[neg])
        c3[neg] = (np.sinh(s) - s) / s**3
    return c2, c3


def kepler_propagate(pos0: np.ndarray, vel0: np.ndarray, dt_days: float,
                     mu: float = MU_SUN) -> tuple[np.ndarray, np.ndarray]:
    """Vectorised two-body propagation (universal variables).

    pos0/vel0: (N, 3) heliocentric ecliptic states (AU, AU/day).  Returns
    propagated pos/vel at ``dt_days`` from the initial epoch (scalar, may
    be negative).  Objects that fail to converge get NaN rows.
    """
    pos0 = np.asarray(pos0, dtype=float)
    vel0 = np.asarray(vel0, dtype=float)
    if dt_days == 0.0:
        return pos0.copy(), vel0.copy()
    sqrt_mu = np.sqrt(mu)
    r0 = np.linalg.norm(pos0, axis=1)
    v2 = np.einsum("ij,ij->i", vel0, vel0)
    rv = np.einsum("ij,ij->i", pos0, vel0)
    alpha = 2.0 / r0 - v2 / mu  # 1/a
    chi = sqrt_mu * np.abs(dt_days) * alpha
    bad = ~np.isfinite(chi) | (np.abs(chi) < 1e-12)
    chi = np.where(bad, sqrt_mu * dt_days / r0, chi) * np.sign(dt_days if dt_days != 0 else 1.0)
    # Newton iterations on the universal Kepler equation.  Stop when
    # >99.999% of objects have converged (a handful of hyperbolic/failed
    # objects never satisfy a strict max-step test and would otherwise
    # force 60 iterations over the whole catalogue).
    for _it in range(30):
        psi = alpha * chi**2
        c2, c3 = _stumpff(psi)
        f_val = ((r0 * rv / sqrt_mu) * chi**2 * c2
                 + (1.0 - alpha * r0) * chi**3 * c3
                 + r0 * chi - sqrt_mu * dt_days)
        df_val = ((r0 * rv / sqrt_mu) * chi * (1.0 - psi * c3)
                  + (1.0 - alpha * r0) * chi**2 * c2 + r0)
        step = -f_val / df_val
        chi = chi + step
        if _it >= 4 and np.mean(np.abs(step) < 1e-12) > 0.99999:
            break
    psi = alpha * chi**2
    c2, c3 = _stumpff(psi)
    f_lag = 1.0 - chi**2 / r0 * c2
    g_lag = dt_days - chi**3 / sqrt_mu * c3
    pos = f_lag[:, None] * pos0 + g_lag[:, None] * vel0
    r = np.linalg.norm(pos, axis=1)
    gdot = 1.0 - chi**2 / r * c2
    fdot = sqrt_mu / (r * r0) * chi * (psi * c3 - 1.0)
    vel = fdot[:, None] * pos0 + gdot[:, None] * vel0
    failed = ~np.isfinite(pos).all(axis=1) | ~np.isfinite(vel).all(axis=1)
    if np.any(failed):
        pos[failed] = np.nan
        vel[failed] = np.nan
    return pos, vel


def hg_vmag(h_mag: np.ndarray, g_phase: np.ndarray, r_au: np.ndarray,
            delta_au: np.ndarray, phase_deg: np.ndarray) -> np.ndarray:
    """Bowell H-G V magnitude (vectorised).  NaN where H is NaN."""
    h = np.asarray(h_mag, dtype=float)
    g = np.where(np.isfinite(g_phase), np.asarray(g_phase, dtype=float), 0.15)
    tan_half = np.tan(np.radians(np.asarray(phase_deg, dtype=float)) / 2.0)
    tan_half = np.clip(tan_half, 0.0, None)
    phi1 = np.exp(-3.33 * tan_half**0.63)
    phi2 = np.exp(-1.87 * tan_half**1.22)
    red = -2.5 * np.log10(np.clip((1.0 - g) * phi1 + g * phi2, 1e-12, None))
    return h + 5.0 * np.log10(np.asarray(r_au) * np.asarray(delta_au)) + red


_DESIG_YEAR_RE = re.compile(r"((?:18|19|20)\d\d)")


def parse_discovery_year(desig: str, numbered: bool) -> float:
    """Discovery-year proxy from a provisional/comet designation.

    Numbered objects (desig is the catalogue number) have no designation
    year, so return NaN; callers should report the numbered fraction
    separately rather than treating NaN as undiscovered-recently.
    """
    if numbered or desig is None:
        return np.nan
    m = _DESIG_YEAR_RE.search(str(desig).strip())
    return float(m.group(1)) if m else np.nan


def is_numbered_desig(desig) -> bool:
    return str(desig).strip().isdigit()


def skybot_conesearch(ra_deg: float, dec_deg: float, jd_epoch: float,
                      radius_arcsec: float = 60.0, observer: str = OBSERVER_CODE,
                      timeout: float = 60.0) -> list[dict]:
    """One SkyBoT cone search (SSP HTTP interface, text output).

    Endpoint: https://ssp.imcce.fr/webservices/skybot/api/conesearch.php
    with the non-standard parameter names (-ep/-ra/-dec/-rs, arcsec).
    Returns one dict per object found: num, name, dist_arcsec (from the
    cone centre), vmag, err_arcsec, rate_arcsec_h, dist_au, sun_dist_au.
    An HTTP 204 (empty body) means no objects in the cone.  Raises on
    transport errors so callers can record the service as unavailable
    rather than silently treating it as no matches.
    """
    import requests

    url = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
    params = {"-ep": jd_epoch, "-ra": ra_deg, "-dec": dec_deg,
              "-rs": radius_arcsec, "-mime": "text", "-output": "basic",
              "-observer": observer, "-filter": 0, "-objFilter": "101",
              "-from": "palomar-now"}
    resp = requests.get(url, params=params, timeout=timeout,
                        headers={"User-Agent": "palomar-now/run_astlabel"})
    resp.raise_for_status()
    if resp.status_code == 204 or not resp.text.strip():
        return []
    rows = []
    for line in resp.text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) < 12:
            continue
        def _f(x):
            try:
                return float(x)
            except ValueError:
                return np.nan
        rows.append({"num": parts[0], "name": parts[1], "ra_h": parts[2],
                     "dec_deg": parts[3], "class": parts[4],
                     "vmag": _f(parts[5]), "err_arcsec": _f(parts[6]),
                     "dist_arcsec": _f(parts[7]),
                     "rate_arcsec_h": float(np.hypot(_f(parts[8]), _f(parts[9]))),
                     "dist_au": _f(parts[10]), "sun_dist_au": _f(parts[11])})
    return rows


# ---------------------------------------------------------------------------
# Catalogue preparation
# ---------------------------------------------------------------------------


def catalogue_paths(cat_dir: Path) -> dict:
    return {"table": cat_dir / "catalogue.parquet",
            "meta": cat_dir / "catalogue_meta.json",
            "chunks": cat_dir / "chunks"}


def fetch_catalogue(cat_dir: Path, force: bool = False) -> pd.DataFrame:
    """Download (once) and cache the unified asteroid+comet catalogue."""
    import kete

    paths = catalogue_paths(Path(cat_dir))
    if paths["table"].exists() and not force:
        return pd.read_parquet(paths["table"])
    import datetime

    t0 = time.time()
    orb = kete.mpc.fetch_known_orbit_data()
    com = kete.mpc.fetch_known_comet_orbit_data()
    orb = orb.assign(desig=orb["desig"].astype(str), is_comet=False)
    com = com.assign(desig=com["desig"].astype(str), is_comet=True,
                     h_mag=np.nan, g_phase=np.nan, name=np.nan, arc_len=np.nan)
    cols = ["desig", "group_name", "peri_dist", "ecc", "incl", "lon_node",
            "peri_arg", "peri_time", "epoch", "h_mag", "g_phase", "name",
            "arc_len", "is_comet"]
    table = pd.concat([orb[cols], com[cols]], ignore_index=True)
    table["numbered"] = [is_numbered_desig(d) for d in table["desig"]]
    table["discovery_year"] = [parse_discovery_year(d, n) for d, n in
                               zip(table["desig"], table["numbered"])]
    paths["table"].parent.mkdir(parents=True, exist_ok=True)
    table.to_parquet(paths["table"], index=False)
    meta = {
        "downloaded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "kete_version": kete.__version__,
        "n_asteroids_mpcorb": int(len(orb)),
        "n_comets": int(len(com)),
        "n_total": int(len(table)),
        "n_numbered": int(table["numbered"].sum()),
        "catalogue_epoch_jd_median": float(np.nanmedian(table["epoch"])),
        "sources": {
            "asteroids": "https://minorplanetcenter.net/Extended_Files/mpcorb_extended.json.gz",
            "comets": "https://minorplanetcenter.net/Extended_Files/cometels.json.gz",
        },
        "fetch_seconds": round(time.time() - t0, 1),
    }
    paths["meta"].write_text(json.dumps(meta, indent=2))
    print(json.dumps(meta, indent=2), flush=True)
    return table


def build_chunks(cat_dir: Path, chunk_size: int = 200_000, workers: int = 1) -> None:
    """Convert catalogue slices to chunk state arrays (pos/vel/epoch .npy).

    Plain arrays rather than SimultaneousStates parquet: catalogue epochs
    are not all identical (comets and some asteroids differ), and
    SimultaneousStates requires a common epoch.  Order matches
    catalogue.parquet exactly.
    """
    import kete

    paths = catalogue_paths(Path(cat_dir))
    paths["chunks"].mkdir(parents=True, exist_ok=True)
    table = pd.read_parquet(paths["table"])
    spans = [(i, table.iloc[i:i + chunk_size]) for i in range(0, len(table), chunk_size)]
    todo = [(i // chunk_size, sub) for i, sub in spans
            if not (paths["chunks"] / f"chunk{i // chunk_size:03d}_pos.npy").exists()]
    print(f"chunks: {len(spans)} total, {len(todo)} to build", flush=True)
    for ci, sub in todo:
        states = kete.conversion.table_to_states(sub)
        pos = np.array([np.asarray(s.pos, dtype=float) for s in states])
        vel = np.array([np.asarray(s.vel, dtype=float) for s in states])
        epoch = np.array([float(s.jd) for s in states])
        for name, arr in ((f"chunk{ci:03d}_pos.npy", pos), (f"chunk{ci:03d}_vel.npy", vel),
                          (f"chunk{ci:03d}_epoch.npy", epoch)):
            out = paths["chunks"] / name
            np.save(out.with_suffix(".tmp.npy"), arr)
            os.replace(out.with_suffix(".tmp.npy"), out)
        print(f"chunk {ci}: {len(sub)} states", flush=True)


# --- reference-state building (parallel over epoch x chunk) ----------------

_G: dict = {}


def _init_ref_worker(cat_dir: str, ref_root: str) -> None:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _G["cat_dir"] = Path(cat_dir)
    _G["ref_root"] = Path(ref_root)


def _build_ref_chain(task: tuple) -> dict:
    """Propagate one catalogue chunk along a monotonic epoch chain.

    Chaining matters for speed: every step integrates only one grid step
    (default 91 d) from the previous reference states, instead of
    re-integrating up to ~8 years from the catalogue epoch for every
    reference epoch.  Shards are written per epoch and reused when
    present (resumable; a present shard also seeds the next step).
    """
    import kete

    ci, epochs_seq = int(task[0]), [float(e) for e in task[1]]
    paths = catalogue_paths(_G["cat_dir"])
    cdir = paths["chunks"]
    pos_cur = np.load(cdir / f"chunk{ci:03d}_pos.npy")
    vel_cur = np.load(cdir / f"chunk{ci:03d}_vel.npy")
    epoch_cur = np.load(cdir / f"chunk{ci:03d}_epoch.npy")
    t0 = time.time()
    n_done = 0
    for epoch_jd in epochs_seq:
        out_dir = _G["ref_root"] / f"epoch_{epoch_jd:.1f}"
        out_dir.mkdir(parents=True, exist_ok=True)
        pos_path = out_dir / f"chunk{ci:03d}_pos.npy"
        vel_path = out_dir / f"chunk{ci:03d}_vel.npy"
        if pos_path.exists() and vel_path.exists():
            pos_cur = np.load(pos_path)
            vel_cur = np.load(vel_path)
            epoch_cur = np.full(len(pos_cur), epoch_jd)
            continue
        states = [kete.State("", float(epoch_cur[i]), pos_cur[i], vel_cur[i],
                             kete.Frames.Ecliptic) for i in range(len(pos_cur))]
        propagated = list(kete.propagation.propagate_n_body(states, epoch_jd))
        pos_cur = np.array([np.asarray(s.pos, dtype=float) for s in propagated])
        vel_cur = np.array([np.asarray(s.vel, dtype=float) for s in propagated])
        epoch_cur = np.full(len(pos_cur), epoch_jd)
        np.save(pos_path.with_suffix(".tmp.npy"), pos_cur)
        np.save(vel_path.with_suffix(".tmp.npy"), vel_cur)
        os.replace(pos_path.with_suffix(".tmp.npy"), pos_path)
        os.replace(vel_path.with_suffix(".tmp.npy"), vel_path)
        n_done += 1
    return {"chunk": ci, "epochs": f"{epochs_seq[0]}..{epochs_seq[-1]}",
            "n_written": n_done,
            "seconds": round(time.time() - t0, 1)}


def build_refs(root: Path, cat_dir: Path, ref_dir: Path, epochs: list[float], workers: int) -> None:
    paths = catalogue_paths(Path(cat_dir))
    n_chunks = len(list(paths["chunks"].glob("chunk*_pos.npy")))
    try:
        cat_epoch = float(json.loads(paths["meta"].read_text())["catalogue_epoch_jd_median"])
    except Exception:
        cat_epoch = float(np.median(epochs))
    e0 = min(epochs, key=lambda e: abs(e - cat_epoch))
    forward = sorted(e for e in epochs if e >= e0)
    backward = sorted((e for e in epochs if e <= e0), reverse=True)
    tasks = [(ci, forward) for ci in range(n_chunks)] + [(ci, backward) for ci in range(n_chunks)]
    print(f"ref chains: {len(tasks)} ({n_chunks} chunks x forward/backward from e0={e0}, "
          f"catalogue epoch {cat_epoch})", flush=True)
    import multiprocessing as mp

    ctx = mp.get_context("fork")
    t0 = time.time()
    done = 0
    with ctx.Pool(processes=max(1, workers), maxtasksperchild=4,
                  initializer=_init_ref_worker, initargs=(str(cat_dir), str(ref_dir))) as pool:
        for res in pool.imap_unordered(_build_ref_chain, tasks):
            done += 1
            print(f"[{done}/{len(tasks)}] {res} ({time.time()-t0:.0f}s elapsed)", flush=True)
    # Merge chunks per epoch into pos.npy/vel.npy (+ meta).
    ref_root = Path(ref_dir)
    for e in epochs:
        out_dir = ref_root / f"epoch_{e:.1f}"
        poss, vels = [], []
        for ci in range(n_chunks):
            poss.append(np.load(out_dir / f"chunk{ci:03d}_pos.npy"))
            vels.append(np.load(out_dir / f"chunk{ci:03d}_vel.npy"))
        pos = np.concatenate(poss)
        vel = np.concatenate(vels)
        np.save(out_dir / "pos.tmp.npy", pos)
        np.save(out_dir / "vel.tmp.npy", vel)
        os.replace(out_dir / "pos.tmp.npy", out_dir / "pos.npy")
        os.replace(out_dir / "vel.tmp.npy", out_dir / "vel.npy")
        meta = {"epoch_jd": e, "n": int(len(pos)),
                "n_nan_pos": int((~np.isfinite(pos).all(axis=1)).sum())}
        (out_dir / "meta.json").write_text(json.dumps(meta, indent=2))
        print(f"merged epoch {e}: {meta}", flush=True)


# ---------------------------------------------------------------------------
# Per-night labelling
# ---------------------------------------------------------------------------


def _observer_state(jd: float):
    """(pos, vel) heliocentric ecliptic, AU and AU/day, Palomar (675)."""
    import kete

    st = kete.spice.mpc_code_to_ecliptic(OBSERVER_CODE, float(jd))
    return np.asarray(st.pos, dtype=float), np.asarray(st.vel, dtype=float)


def _load_ref_epoch(ref_root: Path, epoch_jd: float):
    key = round(float(epoch_jd), 1)
    cache = _G.setdefault("ref_cache", {})
    if key not in cache:
        if len(cache) >= 3:
            cache.pop(next(iter(cache)))
        d = ref_root / f"epoch_{key:.1f}"
        pos = np.load(d / "pos.npy", mmap_mode="r")
        vel = np.load(d / "vel.npy", mmap_mode="r")
        cache[key] = (float(key), np.asarray(pos), np.asarray(vel))
    return cache[key]


def _nearest_ref_epoch(ref_root: Path, jd: float) -> float:
    epochs = _G["ref_epochs"]
    return float(epochs[int(np.argmin(np.abs(np.asarray(epochs) - jd)))])


def _irsa_exptime(root: Path, night: str) -> pd.DataFrame:
    import pyarrow.parquet as pq

    from run_shadow_test import irsa_path

    path = irsa_path(root, night)
    if not path.exists():
        return pd.DataFrame(columns=["pid", "exptime"])
    return pq.read_table(path, columns=["pid", "exptime"]).to_pandas()


def _init_label_worker(root: str, neigh: dict, cat_dir: str, ref_root: str,
                       out_dir: str, overwrite: bool, params: dict,
                       ref_epochs: list) -> None:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    _G.clear()
    _G["root"] = Path(root)
    _G["neigh"] = neigh
    _G["out_dir"] = Path(out_dir)
    _G["overwrite"] = overwrite
    _G["params"] = params
    _G["ref_epochs"] = ref_epochs
    _G["ref_disk_root"] = Path(ref_root)
    table = pd.read_parquet(catalogue_paths(Path(cat_dir))["table"],
                            columns=["desig", "h_mag", "g_phase", "numbered",
                                     "discovery_year"])
    _G["desig"] = table["desig"].to_numpy(dtype=str)
    _G["h_mag"] = table["h_mag"].to_numpy(dtype=float)
    _G["g_phase"] = table["g_phase"].to_numpy(dtype=float)
    _G["numbered"] = table["numbered"].to_numpy(dtype=bool)
    _G["disc_year"] = table["discovery_year"].to_numpy(dtype=float)
    _G["obs_cache"] = {}


def _observer_cached(jd: float):
    cache = _G["obs_cache"]
    key = round(float(jd), 6)
    if key not in cache:
        if len(cache) >= 4:
            cache.pop(next(iter(cache)))
        cache[key] = _observer_state(jd)
    return cache[key]


def _exact_candidates(obj_idx: np.ndarray, jd_ref: float, jd_mid: float,
                      obs_pos: np.ndarray):
    """Exact n-body topocentric quantities for candidate objects.

    Propagates the reference-epoch states with kete's n-body integrator to
    ``jd_mid``, back-propagates along velocity by the light-travel time,
    and returns (unit_equatorial, dist_au, sun_dist_au, rate_deg_day,
    vel_ecliptic_at_emission).
    """
    import kete

    _, ref_pos, ref_vel = _load_ref_epoch(_G["ref_disk_root"], jd_ref)
    desig = _G["desig"]
    states = []
    for j in obj_idx:
        states.append(kete.State(str(desig[j]), float(jd_ref),
                                 np.asarray(ref_pos[j], dtype=float),
                                 np.asarray(ref_vel[j], dtype=float),
                                 kete.Frames.Ecliptic))
    propagated = list(kete.propagation.propagate_n_body(states, float(jd_mid)))
    pos_mid = np.array([np.asarray(s.pos, dtype=float) for s in propagated])
    vel_mid = np.array([np.asarray(s.vel, dtype=float) for s in propagated])
    rel = pos_mid - obs_pos[None, :]
    dist = np.linalg.norm(rel, axis=1)
    pos_em = pos_mid - vel_mid * (dist / C_AU_DAY)[:, None]
    rel_em = pos_em - obs_pos[None, :]
    dist_em = np.linalg.norm(rel_em, axis=1)
    unit_eq = ecliptic_to_equatorial(rel_em)
    unit_eq = unit_eq / np.linalg.norm(unit_eq, axis=1, keepdims=True)
    sun_dist = np.linalg.norm(pos_em, axis=1)
    return unit_eq, dist_em, sun_dist, pos_em, vel_mid


def label_night(night: str) -> dict:
    import pyarrow.parquet as pq
    from scipy.spatial import cKDTree

    root: Path = _G["root"]
    out_dir: Path = _G["out_dir"]
    out_path = out_dir / f"{night}.parquet"
    params = _G["params"]
    if out_path.exists() and not _G.get("overwrite"):
        return {"night": night, "status": "skipped", "survivors": 0, "matched": 0}
    import diskguard

    diskguard.wait_for_memory()
    t0 = time.time()
    alerts = root / "data" / "alerts"
    path = alerts / night / "oneoff.parquet"

    base_cols = ["candid", "jd", "pid", "jd_mid", "asteroid_now", "asteroid_alert",
                 "ast_desig", "ast_offset_arcsec", "ast_vmag", "ast_rate_deg_day",
                 "ast_dist_au", "ast_sun_dist_au", "ast_h_mag", "ast_g_phase",
                 "ast_discovery_year", "ast_numbered", "ast_pos_uncertainty_arcsec",
                 "ssdistnr", "ssnamenr", "magpsf"]
    if not path.exists():
        survivors = pd.DataFrame()
    else:
        df = pq.read_table(path).to_pandas()
        irsa = cuts._irsa_for_night(root, night)
        survivors, _flow = cuts.apply_cuts(df, irsa=irsa, night=night,
                                           neighbour_count=_G["neigh"])
    if len(survivors) == 0:
        out = pd.DataFrame({c: pd.Series(dtype=float) for c in base_cols})
        out["asteroid_now"] = pd.Series(dtype=bool)
        out["asteroid_alert"] = pd.Series(dtype=bool)
        out["ast_desig"] = pd.Series(dtype=str)
        out["ast_numbered"] = pd.Series(dtype=bool)
        out.to_parquet(out_path, index=False)
        return {"night": night, "status": "done", "survivors": 0, "matched": 0,
                "seconds": round(time.time() - t0, 1)}

    exptime_by_pid = {}
    irsa_ex = _irsa_exptime(root, night)
    if len(irsa_ex):
        exptime_by_pid = dict(zip(irsa_ex["pid"].to_numpy(),
                                  irsa_ex["exptime"].to_numpy(dtype=float)))
    exptime = np.array([exptime_by_pid.get(p, 30.0) for p in survivors["pid"].to_numpy()], dtype=float)
    exptime = np.where(np.isfinite(exptime) & (exptime > 0), exptime, 30.0)
    jd_mid_all = survivors["jd"].to_numpy(dtype=float) + exptime / 2.0 / 86400.0 + float(params.get("time_shift_days", 0.0))

    n = len(survivors)
    best_offset = np.full(n, np.nan)
    best_obj = np.full(n, -1, dtype=np.int64)
    best_info = {}  # survivor row -> (vmag, rate, dist, sun_dist)

    bin_width = float(params["bin_hours"]) / 24.0
    bin_id = np.floor(jd_mid_all / bin_width).astype(np.int64)
    surv_unit = radec_to_unit(survivors["ra"].to_numpy(dtype=float),
                              survivors["dec"].to_numpy(dtype=float))
    chord = 2.0 * np.sin(np.radians(float(params["preselect_deg"])) / 2.0)

    for b in np.unique(bin_id):
        rows = np.flatnonzero(bin_id == b)
        bin_centre = (float(b) + 0.5) * bin_width
        jd_ref = _nearest_ref_epoch(_G["ref_disk_root"], bin_centre)
        _, ref_pos, ref_vel = _load_ref_epoch(_G["ref_disk_root"], jd_ref)
        dt = bin_centre - jd_ref
        pos_b, _vel_b = kepler_propagate(np.asarray(ref_pos), np.asarray(ref_vel), dt)
        obs_pos_b, _ = _observer_cached(bin_centre)
        rel_eq = ecliptic_to_equatorial(pos_b - obs_pos_b[None, :])
        norms = np.linalg.norm(rel_eq, axis=1)
        ok = np.isfinite(norms) & (norms > 0)
        unit = np.full_like(rel_eq, np.nan)
        unit[ok] = rel_eq[ok] / norms[ok, None]
        tree = cKDTree(unit[ok])
        ok_idx = np.flatnonzero(ok)
        neighbour_lists = tree.query_ball_point(surv_unit[rows], r=chord)
        pair_rows, pair_objs = [], []
        for li, lst in enumerate(neighbour_lists):
            if lst:
                pair_rows.extend([rows[li]] * len(lst))
                pair_objs.extend(ok_idx[np.asarray(lst)].tolist())
        if not pair_rows:
            continue
        pair_rows = np.asarray(pair_rows, dtype=np.int64)
        pair_objs = np.asarray(pair_objs, dtype=np.int64)
        # Exact evaluation, grouped by exposure mid-time.
        exposure_mid = jd_mid_all[pair_rows]
        for jd_mid in np.unique(exposure_mid):
            sel = np.flatnonzero(exposure_mid == jd_mid)
            objs_here = pair_objs[sel]
            rows_here = pair_rows[sel]
            uniq_objs, inverse = np.unique(objs_here, return_inverse=True)
            obs_pos, obs_vel = _observer_cached(float(jd_mid))
            unit_eq, dist_em, sun_dist, pos_em, vel_mid = _exact_candidates(
                uniq_objs, jd_ref, float(jd_mid), obs_pos)
            offsets = angsep_arcsec(surv_unit[rows_here], unit_eq[inverse])
            # Per-object quantities for the survivors whose best improves.
            rel_vel_eq = ecliptic_to_equatorial(vel_mid - obs_vel[None, :])
            # phase angle at the object (Sun-object-observer)
            to_sun = -pos_em
            to_obs = obs_pos[None, :] - pos_em
            cos_phase = np.einsum("ij,ij->i", to_sun, to_obs) / (
                np.linalg.norm(to_sun, axis=1) * np.linalg.norm(to_obs, axis=1))
            phase_deg = np.degrees(np.arccos(np.clip(cos_phase, -1.0, 1.0)))
            vmag_all = hg_vmag(_G["h_mag"][uniq_objs], _G["g_phase"][uniq_objs],
                               sun_dist, dist_em, phase_deg)
            # sky rate: transverse relative velocity / distance (rad/day)
            rel_vec = ecliptic_to_equatorial(pos_em - obs_pos[None, :])
            los = rel_vec / np.linalg.norm(rel_vec, axis=1, keepdims=True)
            v_trans = rel_vel_eq - np.einsum("ij,ij->i", rel_vel_eq, los)[:, None] * los
            rate_deg = np.degrees(np.linalg.norm(v_trans, axis=1) / dist_em)
            for k in range(len(sel)):
                r = int(rows_here[k])
                off = float(offsets[k])
                if not np.isfinite(off):
                    continue
                if not np.isfinite(best_offset[r]) or off < best_offset[r]:
                    j = int(uniq_objs[inverse[k]])
                    best_offset[r] = off
                    best_obj[r] = j
                    best_info[r] = (float(vmag_all[inverse[k]]),
                                    float(rate_deg[inverse[k]]),
                                    float(dist_em[inverse[k]]),
                                    float(sun_dist[inverse[k]]))

    match_radius = float(params["match_radius_arcsec"])
    asteroid_now = np.isfinite(best_offset) & (best_offset <= match_radius) & (best_obj >= 0)
    ssdist = pd.to_numeric(survivors.get("ssdistnr"), errors="coerce").to_numpy(dtype=float) \
        if "ssdistnr" in survivors.columns else np.full(n, np.nan)
    desig = _G["desig"]
    out = pd.DataFrame({
        "candid": survivors["candid"].to_numpy(),
        "jd": survivors["jd"].to_numpy(dtype=float),
        "pid": survivors["pid"].to_numpy(),
        "jd_mid": jd_mid_all,
        "asteroid_now": asteroid_now,
        "asteroid_alert": (ssdist >= 0) & (ssdist <= MATCH_RADIUS_DEFAULT),
        "ast_desig": np.where(best_obj >= 0, desig[np.maximum(best_obj, 0)], ""),
        "ast_offset_arcsec": best_offset,
        "ast_vmag": np.array([best_info.get(i, (np.nan,) * 4)[0] for i in range(n)]),
        "ast_rate_deg_day": np.array([best_info.get(i, (np.nan,) * 4)[1] for i in range(n)]),
        "ast_dist_au": np.array([best_info.get(i, (np.nan,) * 4)[2] for i in range(n)]),
        "ast_sun_dist_au": np.array([best_info.get(i, (np.nan,) * 4)[3] for i in range(n)]),
        "ast_h_mag": _G["h_mag"][np.maximum(best_obj, 0)],
        "ast_g_phase": _G["g_phase"][np.maximum(best_obj, 0)],
        "ast_discovery_year": _G["disc_year"][np.maximum(best_obj, 0)],
        "ast_numbered": _G["numbered"][np.maximum(best_obj, 0)] & (best_obj >= 0),
        "ast_pos_uncertainty_arcsec": np.full(n, np.nan),
        "ssdistnr": ssdist,
        "ssnamenr": survivors["ssnamenr"].to_numpy() if "ssnamenr" in survivors.columns else "",
        "magpsf": pd.to_numeric(survivors.get("magpsf"), errors="coerce").to_numpy(dtype=float)
        if "magpsf" in survivors.columns else np.full(n, np.nan),
    })
    out.loc[best_obj < 0, ["ast_h_mag", "ast_g_phase", "ast_discovery_year"]] = np.nan
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(".tmp.parquet")
    out.to_parquet(tmp, index=False)
    os.replace(tmp, out_path)
    import resource

    return {"night": night, "status": "done", "survivors": int(n),
            "matched": int(asteroid_now.sum()),
            "seconds": round(time.time() - t0, 1),
            "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0)}


def _label_night_entry(night: str) -> dict:
    return label_night(night)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=".")
    ap.add_argument("--nights", nargs="*", default=None)
    ap.add_argument("--cat-dir", default=None, help="default <root>/data/astcatalogue")
    ap.add_argument("--ref-dir", default=None, help="default <root>/data/astrefstates")
    ap.add_argument("--out-dir", default=None, help="default <root>/results/astlabels")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--chunk-size", type=int, default=200_000)
    ap.add_argument("--ref-step-days", type=float, default=91.0)
    ap.add_argument("--bin-hours", type=float, default=1.0)
    ap.add_argument("--preselect-deg", type=float, default=0.30)
    ap.add_argument("--match-radius-arcsec", type=float, default=MATCH_RADIUS_DEFAULT)
    ap.add_argument("--open-main", action="store_true",
                    help="allow main-sample nights (only after the freeze)")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--time-shift-days", type=float, default=0.0,
                    help="shift exposure mid-times by this many days for labelling only "
                         "(chance-coincidence measurement; positions unchanged)")
    ap.add_argument("--prepare-catalogue", action="store_true",
                    help="download/cache the catalogue and build state chunks, then exit")
    ap.add_argument("--build-refs", action="store_true",
                    help="n-body propagate the catalogue to the reference-epoch grid, then exit")
    ap.add_argument("--force-download", action="store_true")
    args = ap.parse_args(argv)

    from run_shadow_test import select_primary_nights

    root = Path(args.root)
    cat_dir = Path(args.cat_dir) if args.cat_dir else root / "data" / "astcatalogue"
    ref_dir = Path(args.ref_dir) if args.ref_dir else root / "data" / "astrefstates"
    out_dir = Path(args.out_dir) if args.out_dir else root / "results" / "astlabels"

    if args.prepare_catalogue:
        fetch_catalogue(cat_dir, force=args.force_download)
        build_chunks(cat_dir, chunk_size=args.chunk_size, workers=args.workers)
        return 0

    primary, skipped = select_primary_nights(root, args.nights, args.open_main)
    print(f"nights: {len(primary)} (skipped truncated={len(skipped['truncated'])} "
          f"no_irsa={len(skipped['no_irsa'])} no_pids={len(skipped['no_pids'])})", flush=True)
    if not primary:
        raise SystemExit("no nights selected")
    epochs = reference_epochs(primary, step_days=args.ref_step_days)
    print(f"reference epochs: {len(epochs)} from {epochs[0]} to {epochs[-1]}", flush=True)

    if args.build_refs:
        if not catalogue_paths(cat_dir)["chunks"].exists():
            fetch_catalogue(cat_dir, force=args.force_download)
            build_chunks(cat_dir, chunk_size=args.chunk_size, workers=args.workers)
        build_refs(root, cat_dir, ref_dir, epochs, workers=max(1, args.workers))
        return 0

    alerts = root / "data" / "alerts"
    paths = [alerts / n / "oneoff.parquet" for n in primary
             if (alerts / n / "oneoff.parquet").exists()]
    print(f"C2 neighbour pass over {len(paths)} files"
          + ("" if args.open_main else " (tuning only: C2 INCOMPLETE)"), flush=True)
    neigh = cuts.neighbour_counts_for_files(paths)
    neigh_dict = neigh.to_dict()

    todo = [n for n in primary if args.overwrite or not (out_dir / f"{n}.parquet").exists()]
    print(f"nights to label: {len(todo)} of {len(primary)}", flush=True)
    if not todo:
        return 0

    params = {"bin_hours": args.bin_hours, "preselect_deg": args.preselect_deg,
              "match_radius_arcsec": args.match_radius_arcsec,
              "time_shift_days": float(args.time_shift_days)}
    import multiprocessing as mp

    ctx = mp.get_context("fork")
    results = []
    t0 = time.time()
    with ctx.Pool(processes=max(1, args.workers), maxtasksperchild=4,
                  initializer=_init_label_worker,
                  initargs=(str(root), neigh_dict, str(cat_dir), str(ref_dir),
                            str(out_dir), bool(args.overwrite), params, epochs)) as pool:
        for res in pool.imap_unordered(_label_night_entry, todo):
            results.append(res)
            print(res, flush=True)
    tot_s = sum(r.get("survivors", 0) for r in results)
    tot_m = sum(r.get("matched", 0) for r in results)
    peak = max([r.get("peak_rss_mb", 0) for r in results], default=0)
    per_night = [r["seconds"] / max(1, r.get("survivors", 1)) * 1000.0 for r in results if "seconds" in r]
    print(f"done {len(results)} nights: survivors={tot_s} matched={tot_m} "
          f"frac={tot_m / tot_s if tot_s else 0:.4f} in {time.time() - t0:.0f}s wall; "
          f"worker peak RSS max={peak} MB; "
          f"median night seconds={np.median([r.get('seconds',0) for r in results]):.1f} "
          f"-> {out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
