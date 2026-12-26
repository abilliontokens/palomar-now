"""Candidate dossiers (preregistration.md section 9, plan Phase 8).

For each unexplained flash (``candid``, night) this downloads or derives,
and writes into ``results/candidates/<candid>/``:

- ``dossier.md`` and ``dossier.json``: everything below, plus the proposed
  evidence tier (plan section 7: 0 explained, 1 single unexplained, 2 repeats
  or a pattern, 3 independently confirmed -- Tier 3 is never proposed
  automatically; it needs an independent-confirmation entry added by hand);
- ``cutout_science.png`` / ``cutout_template.png`` / ``cutout_difference.png``
  and a three-panel ``cutout_montage.png``: from the Fink API
  (``api.ztf.fink-portal.org/api/v1/cutouts``) where Fink has the object, else
  from the IRSA image service (IBE cutouts of the science, difference and
  reference images, rendered with a zscale stretch);
- ``neighbours_5arcsec.csv``: every kept ZTF alert within 5" of the flash at
  any epoch, from the kept per-night tables (``oneoff`` + ``sample``),
  de-duplicated by ``candid`` -- plus ``neighbours_1p5arcsec.csv``, the
  C2-radius subset (a Tier-2 repeat is >= 2 unexplained flashes, so a row
  here flags the ``ndethist`` history rather than the survivor set: C2
  survivors cannot have one);
- ``coverage_neighbours.csv``: the IRSA images covering the position within
  +/-3 nights of the flash, and whether each ``pid`` appears in a public-alert
  pid list; ``ncovhist``/history span from the alert packet are in the
  markdown;
- ``q3_ranking.csv`` (written by :func:`main` next to the dossiers): the
  Amendment-2-G selection of every unexplained flash inside the DFS at
  42,164 km, ranked by the Tier-2 rules, deeper flashes first, mover
  tracklets last (likely asteroids).

Checks assembled per flash: satellite nearest misses from ``satmatch``
(best overall and best per altitude class against the Amendment-1 thresholds,
plus the nearest GEO object), shadow depth from ``shadow_indep`` (geocentric
angle and umbra depth in km at 42,164 / 26,371 / 16,371 / 8,371 km, and the
DFS margin in degrees at 42,164 km), Moon separation/illumination, the mover
tracklet label (from the flash table's ``mover_*`` columns when present, else
computed for that night), the same-exposure great-circle test (>= 3 unexplained
flashes on one circle within 5", the Tier-2 train rule), Gaia DR3 cone (90"
query, proper-motion-propagated to mid-exposure, 5" match both ways; a Gaia
source within 1.5" propagated explains a star flash), PS1 / Legacy Survey deep
cutouts and links, TNS (public search with the API route used only when
``TNS_API_KEY``/``TNS_BOT_ID``/``TNS_BOT_NAME`` are set), SkyBoT at the flash
epoch (``ssp.imcce.fr`` cone search) and MPC MPChecker, the MPC NEOCP list
(for flashes within 30 days of today), IRSA DR forced-photometry history
(``nph_light_curves``; this is the DR detection history, not per-visit forced
magnitudes -- forced photometry needs an IRSA account), and the
"ways to explain it away" checklist (:func:`build_checklist`), each item
``explains`` / ``likely`` / ``inconclusive`` / ``excluded`` / ``not_checked``
with its evidence. The tier proposal (:func:`propose_tier`) follows from the
checklist: any ``explains`` -> 0, else any pattern (Tier-2 train rule, repeat
detection at the position, or a mover tracklet) -> 2, else 1.

Blind rule: candidate tables are read for tuning nights only unless
``--open-main`` is given (selector, explicit candidates, neighbour scan).
Image-level data (IRSA rows, ``pids`` lists) carry no candidate information
and are read for any night (preregistration section 3).

External services are called at <= 1 request/s per host (TNS: 1 per 10 s)
through a shared rate limiter and cached under ``data/dossier_cache/``
(override with ``--cache-dir``); failed requests are never cached. Gaia DR3 is
one TAP query per ``GAIA_BATCH`` candidates, split into per-candidate cache
entries. An unreachable service leaves the corresponding checklist item
``not_checked`` with the error recorded -- it is never recorded as "no match".

Usage (server, from the repo root, tuning nights)::

    .venv/bin/python src/dossier.py select --flashes results/tuning_shadow_flashes.parquet
    .venv/bin/python src/dossier.py build --root . --flashes results/tuning_shadow_flashes.parquet --top 5
    .venv/bin/python src/dossier.py build --root . --candid 105... --night 20191119
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path
from urllib.parse import urlencode, urlparse

import requests

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

import blind  # noqa: E402
import coverage as cov  # noqa: E402

UA = "palomar-now dossier (github.com/abilliontokens/palomar-now; contact: study owner)"
MIN_INTERVAL_S = 1.0  # >= 1 s between requests to any one host
USER_AGENT = UA
FINK_BASE = "https://api.ztf.fink-portal.org/api/v1"
IRSA_IBE = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap"
SKYBOT_URL = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
MPCHECKER_URL = "https://minorplanetcenter.net/cgi-bin/mpcheck.cgi"
NEOCP_URL = "https://www.minorplanetcenter.net/iau/NEO/neocp.txt"
IRSA_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
TNS_SEARCH_URL = "https://www.wis-tns.org/search"
LEGACY_JPEG = "https://www.legacysurvey.org/viewer/jpeg-cutout"
LEGACY_LAYER = "ls-dr10"
PS1_FILENAMES = "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py"
PS1_IMAGES = "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi"

BANDS = {1: "g", 2: "r", 3: "i"}
DFS_RADIUS_KM = 42164.0
SHADOW_RADII_KM = (42164.0, 26371.0, 16371.0, 8371.0)
NEIGHBOUR_RADIUS_AS = 5.0
NEIGHBOUR_RADIUS_MIN_AS = 1.5
GAIA_QUERY_RADIUS_AS = 90.0  # covers the bright-star ghost/halo zone
GAIA_MATCH_RADIUS_AS = 5.0
GAIA_EXPLAIN_RADIUS_AS = 1.5
SAME_EXPOSURE_TRAIN_MIN = 3
SAME_EXPOSURE_TRAIN_EXTREME_MAX = 400  # exposures denser than this are skipped (recorded)
TRACKLET_TRAIN_MIN = 3
NEOCP_RECENT_DAYS = 30
COVERAGE_WINDOW_DAYS = 3


def jsonable(value):
    """JSON-safe copy: numpy scalars to python, arrays to lists, NaN/inf to None."""
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return jsonable(value.tolist())
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, float):
        return value if np.isfinite(value) else None
    if isinstance(value, bytes):
        return value.decode("utf-8", "replace")
    return value


def jd_to_iso(jd: float) -> str:
    """UTC ISO timestamp of a Julian date ('' when not finite)."""
    if jd is None or not np.isfinite(jd):
        return ""
    from astropy.time import Time

    return Time(float(jd), format="jd", scale="utc").isot


def sexagesimal(ra_deg: float, dec_deg: float) -> tuple[str, str]:
    """(RA HMS, Dec DMS) strings."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    c = SkyCoord(float(ra_deg) * u.deg, float(dec_deg) * u.deg)
    return (c.ra.to_string(unit=u.hour, sep=" ", precision=1, pad=True),
            c.dec.to_string(unit=u.deg, sep=" ", precision=0, alwayssign=True, pad=True))


def angular_sep_arcsec(ra1, dec1, ra2, dec2) -> np.ndarray:
    """Small-angle-exact great-circle separation (arcsec), broadcastable."""
    r1, d1 = np.radians(np.asarray(ra1, float)), np.radians(np.asarray(dec1, float))
    r2, d2 = np.radians(np.asarray(ra2, float)), np.radians(np.asarray(dec2, float))
    cosang = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(cosang, -1.0, 1.0))) * 3600.0


# ---------------------------------------------------------------------------
# Caching, rate-limited HTTP
# ---------------------------------------------------------------------------

class RateLimiter:
    """At most one request per ``min_interval_s`` per key (default: host)."""

    def __init__(self, min_interval_s: float = MIN_INTERVAL_S, clock=time.monotonic, sleep=time.sleep,
                 per_key: dict | None = None):
        self.min_interval_s = float(min_interval_s)
        self.per_key = per_key or {}
        self._clock = clock
        self._sleep = sleep
        self._last: dict[str, float] = {}

    def wait(self, key: str) -> None:
        now = self._clock()
        last = self._last.get(key)
        delay = 0.0 if last is None else self.per_key.get(key, self.min_interval_s) - (now - last)
        if delay > 0:
            self._sleep(delay)
            now = self._clock()
        self._last[key] = now


class DiskCache:
    """File cache under ``root/<service>/<sha1>.bin`` with a JSON sidecar."""

    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def key(self, service: str, identity: str) -> str:
        return hashlib.sha1(identity.encode("utf-8", "surrogatepass")).hexdigest()

    def _paths(self, service: str, identity: str) -> tuple[Path, Path]:
        k = self.key(service, identity)
        d = self.root / service
        return d / f"{k}.bin", d / f"{k}.json"

    def get(self, service: str, identity: str):
        """Cached (body, meta) or (None, None). Meta: url, status, fetched_at."""
        body_path, meta_path = self._paths(service, identity)
        if body_path.exists() and meta_path.exists():
            try:
                return body_path.read_bytes(), json.loads(meta_path.read_text())
            except Exception:
                return None, None
        return None, None

    def put(self, service: str, identity: str, body: bytes, meta: dict) -> None:
        body_path, meta_path = self._paths(service, identity)
        body_path.parent.mkdir(parents=True, exist_ok=True)
        body_path.write_bytes(body)
        meta_path.write_text(json.dumps(jsonable(meta), indent=1, default=str))

    def discard(self, service: str, identity: str) -> None:
        for path in self._paths(service, identity):
            path.unlink(missing_ok=True)


class HttpClient:
    """Rate-limited, cached HTTP GET/POST. Failures are never cached."""

    def __init__(self, cache: DiskCache | None = None, limiter: RateLimiter | None = None,
                 session=None, max_attempts: int = 3):
        self.cache = cache
        self.limiter = limiter or RateLimiter(per_key={"www.wis-tns.org": 10.0})  # TNS answers 429 when faster
        if session is None:
            import requests

            session = requests.Session()
            session.headers.update({"User-Agent": UA})
        self.session = session
        self.max_attempts = int(max_attempts)
        self.n_requests = 0
        self.n_cache_hits = 0

    @staticmethod
    def identity(service: str, method: str, url: str, params=None, data=None) -> str:
        return f"{service}\n{method.upper()}\n{url}\n{urlencode(params or {}, doseq=True)}\n{urlencode(data or {}, doseq=True)}"

    def forget(self, service: str, method: str, url: str, params=None, data=None) -> None:
        """Drop a cached reply that turned out to be a service error."""
        if self.cache is not None:
            self.cache.discard(service, self.identity(service, method, url, params, data))

    def fetch(self, service: str, method: str, url: str, params=None, data=None,
              timeout: float = 60.0, cache_result: bool = True, retries=None, headers=None) -> tuple[bytes, dict]:
        """(body, meta). Raises requests.HTTPError on a final non-200."""
        identity = self.identity(service, method, url, params, data)
        if cache_result and self.cache is not None:
            body, meta = self.cache.get(service, identity)
            if body is not None:
                self.n_cache_hits += 1
                return body, meta
        host = urlparse(url).netloc
        attempts = self.max_attempts if retries is None else int(retries)
        last_exc = None
        for attempt in range(attempts):
            self.limiter.wait(host)
            try:
                self.n_requests += 1
                resp = self.session.request(method, url, params=params, data=data, timeout=timeout,
                                            headers=headers or None)
            except Exception as exc:  # connection error: retry with backoff
                last_exc = exc
                if attempt + 1 < attempts:
                    time.sleep(2.0 * (attempt + 1))
                continue
            if resp.status_code in (200, 204):  # 204: SkyBoT "no object in the cone"
                body = bytes(resp.content)
                meta = {"service": service, "method": method.upper(), "url": url,
                        "status": int(resp.status_code), "content_type": resp.headers.get("Content-Type", ""),
                        "fetched_at": datetime.now(timezone.utc).isoformat(), "bytes": len(body)}
                if cache_result and self.cache is not None:
                    self.cache.put(service, identity, body, meta)
                return body, meta
            last_exc = requests.HTTPError(f"HTTP {resp.status_code} for {url}", response=resp)
            if resp.status_code not in (429, 500, 502, 503, 504):
                break
            if attempt + 1 < attempts:
                time.sleep(3.0 * (attempt + 1))
        raise last_exc


# ---------------------------------------------------------------------------
# Loading one candidate from the kept tables
# ---------------------------------------------------------------------------

def irsa_path(root: Path, night: str) -> Path:
    suffix = "a" if int(str(night)[6:8]) <= 15 else "b"
    return root / "data" / "irsa_meta" / f"{str(night)[:4]}-{str(night)[4:6]}-{suffix}.parquet"


def load_alert_row(root: Path, night: str, candid: int) -> dict:
    """One kept alert row (dict) from ``data/alerts/<night>/oneoff.parquet``."""
    import pyarrow.parquet as pq

    path = Path(root) / "data" / "alerts" / str(night) / "oneoff.parquet"
    if not path.exists():
        raise FileNotFoundError(f"{path} missing (night {night} not downloaded?)")
    tbl = pq.read_table(path, filters=[("candid", "=", int(candid))])
    if tbl.num_rows != 1:
        raise ValueError(f"candid {candid} appears {tbl.num_rows} times in {path}")
    return jsonable(tbl.to_pylist()[0])


def load_satlabel(root: Path, night: str, candid: int) -> dict | None:
    """Satellite label row + thresholds (None when no label file/row)."""
    import pyarrow.parquet as pq

    path = Path(root) / "results" / "satlabels" / f"{night}.parquet"
    if not path.exists():
        return None
    tbl = pq.read_table(path, filters=[("candid", "=", int(candid))])
    if tbl.num_rows == 0:
        return None
    return jsonable(tbl.to_pylist()[0])


def load_astlabel(root: Path, night: str, candid: int) -> dict | None:
    """Current-catalogue asteroid label row (None when absent)."""
    import pyarrow.parquet as pq

    path = Path(root) / "results" / "astlabels" / f"{night}.parquet"
    if not path.exists():
        return None
    tbl = pq.read_table(path, filters=[("candid", "=", int(candid))])
    if tbl.num_rows == 0:
        return None
    return jsonable(tbl.to_pylist()[0])


def load_flash_row(flashes_path, candid: int) -> dict | None:
    """Row of the flash-level table (--write-flashes output) for candid."""
    if not flashes_path:
        return None
    import pyarrow.parquet as pq

    tbl = pq.read_table(flashes_path, filters=[("candid", "=", int(candid))])
    if tbl.num_rows == 0:
        return None
    return jsonable(tbl.to_pylist()[0])


def load_irsa_image(root: Path, night: str, pid) -> dict | None:
    """IRSA image row (seeing, maglimit, obsjd, exptime, corners) for pid."""
    import pyarrow.parquet as pq

    path = irsa_path(Path(root), str(night))
    if not path.exists():
        return None
    tbl = pq.read_table(path, filters=[("pid", "=", int(pid))])
    if tbl.num_rows == 0:
        return None
    return jsonable(tbl.to_pandas().iloc[0].to_dict())


def load_candidate(root: Path, night: str, candid: int, flashes_path=None) -> dict:
    """Assemble the dossier input for one (candid, night): alert row plus the
    label files and the flash-level row (when available)."""
    root = Path(root)
    alert = load_alert_row(root, night, candid)
    flash = load_flash_row(flashes_path, candid)
    cand = {"alert": alert, "night": str(night), "candid": int(candid),
            "satlabel": load_satlabel(root, night, candid),
            "astlabel": load_astlabel(root, night, candid),
            "flash": flash,
            "image": load_irsa_image(root, night, alert["pid"]) if alert.get("pid") is not None else None}
    cand["jd_mid"] = _candidate_jd_mid(cand)
    return cand


def _candidate_jd_mid(cand: dict) -> float:
    flash = cand.get("flash") or {}
    if flash.get("jd_mid") is not None and np.isfinite(flash["jd_mid"]):
        return float(flash["jd_mid"])
    alert = cand["alert"]
    jd = float(alert["jd"])
    exptime = (cand.get("image") or {}).get("exptime") or alert.get("exptime") or 30.0
    return jd + float(exptime) / 2.0 / 86400.0


def candidate_summary(cand: dict) -> dict:
    """Flat scalar summary of a candidate (used in JSON and the markdown)."""
    alert = cand["alert"]
    flash = cand.get("flash") or {}
    img = cand.get("image") or {}

    def pick(*keys, default=None):
        for src in (flash, alert, img):
            for k in keys:
                if src.get(k) is not None and not (isinstance(src.get(k), float) and np.isnan(src[k])):
                    return src.get(k)
        return default

    jd = float(alert["jd"])
    jd_mid = float(cand["jd_mid"])
    return {
        "candid": int(cand["candid"]), "night": str(cand["night"]),
        "objectId": alert.get("objectId"), "pid": alert.get("pid"),
        "fid": alert.get("fid"), "band": BANDS.get(alert.get("fid"), "?"),
        "ra": float(alert["ra"]), "dec": float(alert["dec"]),
        "jd": jd, "jd_mid": jd_mid, "utc_start": jd_to_iso(jd), "utc_mid": jd_to_iso(jd_mid),
        "magpsf": pick("magpsf"), "group": flash.get("group"),
        "exptime_s": img.get("exptime") or alert.get("exptime"),
        "seeing_arcsec": img.get("seeing"), "maglimit": img.get("maglimit"),
        "infobits": img.get("infobits"),
    }



# ---------------------------------------------------------------------------
# Neighbouring kept alerts and image coverage
# ---------------------------------------------------------------------------

NEIGHBOUR_COLUMNS = ["candid", "objectId", "jd", "fid", "pid", "ra", "dec", "magpsf",
                     "ndethist", "ncovhist", "isdiffpos", "rb", "drb", "ssdistnr", "ssnamenr",
                     "distpsnr1", "sgscore1", "neargaia"]


def allowed_nights(root: Path, open_main: bool, nights=None) -> list[str]:
    """Nights whose candidate tables may be read (the blind rule).

    Explicitly requested main-sample nights refuse (SystemExit) unless
    ``open_main``. With no explicit list the scope is *filtered* to tuning
    nights: main-sample tables are simply never read."""
    alerts = Path(root) / "data" / "alerts"
    explicit = bool(nights)
    candidate = sorted(str(n) for n in nights) if explicit else sorted(
        p.name for p in alerts.glob("*") if p.is_dir() and (p / "done.json").exists())
    if open_main:
        return candidate
    out = []
    for n in candidate:
        if not blind.is_tuning(str(n)):
            if explicit:
                raise SystemExit(
                    f"{n} is a main-sample night; refusing before the freeze run "
                    "(pass --open-main only after the preregistration freeze amendment)")
            continue
        out.append(str(n))
    return out


def _unit_xyz(ra, dec) -> np.ndarray:
    r, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def scan_neighbours(root: Path, targets: pd.DataFrame, nights, radius_arcsec: float = NEIGHBOUR_RADIUS_AS) -> pd.DataFrame:
    """Every kept alert within ``radius_arcsec`` of any target, any epoch.

    ``targets``: DataFrame with candid, ra, dec. The kept per-night tables
    (``oneoff.parquet`` + ``sample.parquet``) are streamed night by night with
    a declination pre-filter (cheapest and exact enough: at dec <= 85 deg,
    |dec diff| <= radius covers every true neighbour); hits are then matched
    exactly. One scan serves every target of the batch. Results are
    de-duplicated by (target, candid) across tables, excluding the target's
    own row; ``source`` says which kept table(s) held the row.
    """
    import pyarrow.parquet as pq
    from scipy.spatial import cKDTree

    targets = targets[["candid", "ra", "dec"]].copy()
    targets["ra"] = pd.to_numeric(targets["ra"], errors="coerce")
    targets["dec"] = pd.to_numeric(targets["dec"], errors="coerce")
    targets = targets[np.isfinite(targets["ra"]) & np.isfinite(targets["dec"])].reset_index(drop=True)
    if len(targets) == 0:
        return pd.DataFrame(columns=["target_candid", "night", "source", "sep_arcsec", *NEIGHBOUR_COLUMNS])
    dec_lo, dec_hi = float(targets["dec"].min()), float(targets["dec"].max())
    halo = radius_arcsec / 3600.0
    t_ra = targets["ra"].to_numpy(float)
    t_dec = targets["dec"].to_numpy(float)
    t_cand = targets["candid"].to_numpy()
    t_tree = cKDTree(_unit_xyz(t_ra, t_dec))
    chord = 2.0 * np.sin(np.radians((radius_arcsec + 0.01) / 3600.0) / 2.0)
    hits: dict[tuple, dict] = {}
    for night in nights:
        night = str(night)
        for source, fname in (("oneoff", "oneoff.parquet"), ("sample", "sample.parquet")):
            path = Path(root) / "data" / "alerts" / night / fname
            if not path.exists():
                continue
            schema = set(pq.read_schema(path).names)
            cols = [c for c in NEIGHBOUR_COLUMNS if c in schema]
            frame = pq.read_table(path, columns=cols,
                                  filters=[("dec", ">=", dec_lo - halo), ("dec", "<=", dec_hi + halo)]).to_pandas()
            if len(frame) == 0:
                continue
            cand = pd.to_numeric(frame["candid"], errors="coerce").to_numpy(dtype=np.int64) if "candid" in frame.columns else np.full(len(frame), -1, dtype=np.int64)
            pos = frame[["ra", "dec"]].to_numpy(float)
            ok = np.flatnonzero(np.isfinite(pos).all(axis=1))
            near = t_tree.query_ball_point(_unit_xyz(pos[ok, 0], pos[ok, 1]), chord)
            pairs = [(int(ok[i]), a) for i, hit in enumerate(near) for a in hit]
            for b, a in pairs:
                sep_ba = float(angular_sep_arcsec(pos[b, 0], pos[b, 1], t_ra[a], t_dec[a]))
                if sep_ba > radius_arcsec:
                    continue
                if int(cand[b]) == int(t_cand[a]):
                    continue
                key = (int(t_cand[a]), int(cand[b]))
                row = {c: (frame[c].iloc[b] if c in frame.columns else None) for c in NEIGHBOUR_COLUMNS}
                row.update({"target_candid": key[0], "night": night, "source": source,
                            "sep_arcsec": sep_ba})
                if key in hits:
                    prev = hits[key]
                    if source not in prev["source"].split("+"):
                        prev["source"] = prev["source"] + "+" + source
                else:
                    hits[key] = row
    cols = ["target_candid", "night", "source", "sep_arcsec", *NEIGHBOUR_COLUMNS]
    out = pd.DataFrame(list(hits.values()), columns=cols)
    if len(out):
        out = out.sort_values(["target_candid", "jd", "sep_arcsec"]).reset_index(drop=True)
    return out


def _night_pids(root: Path, night: str) -> set:
    import pyarrow.parquet as pq

    path = Path(root) / "data" / "alerts" / str(night) / "pids.parquet"
    if not path.exists():
        return set()
    return set(pq.read_table(path, columns=["pid"]).column(0).to_pylist())


def _point_in_quad(ra: float, dec: float, corners_ra, corners_dec) -> bool:
    """Point-in-quadrilateral test in the gnomonic plane about (ra, dec)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    if not (np.all(np.isfinite(corners_ra)) and np.all(np.isfinite(corners_dec))):
        return False
    centre = SkyCoord(float(ra) * u.deg, float(dec) * u.deg, frame="icrs")
    corners = SkyCoord(np.asarray(corners_ra, float) * u.deg, np.asarray(corners_dec, float) * u.deg, frame="icrs")
    x, y = corners.spherical_offsets_to(centre)
    x = np.asarray(x.to_value(u.deg), float)
    y = np.asarray(y.to_value(u.deg), float)
    # centre (0,0) is inside iff the corner polygon winds around it: the
    # cross products of consecutive edge vectors with the point share a sign.
    ex = np.roll(x, -1) - x
    ey = np.roll(y, -1) - y
    cross = ex * (0.0 - y) - ey * (0.0 - x)
    return bool(np.all(cross > 0) or np.all(cross < 0))


def image_coverage(root: Path, cand: dict, window_days: int = COVERAGE_WINDOW_DAYS) -> dict:
    """IRSA images covering the position within +/-``window_days`` of the flash.

    Reads the half-month IRSA chunks overlapping the window (declination
    pre-filtered, then a point-in-quadrilateral test) and, for the flash's
    own and neighbouring nights, whether each covering pid produced a public
    alert (i.e. ZTF covered the position and the stream reported nothing).
    """
    from astropy.time import Time

    root = Path(root)
    s = candidate_summary(cand)
    ra, dec, jd_mid = s["ra"], s["dec"], s["jd_mid"]
    jd_lo, jd_hi = jd_mid - window_days, jd_mid + window_days
    night = Time(jd_lo, format="jd", scale="utc").isot[:10].replace("-", "")
    last = Time(jd_hi, format="jd", scale="utc").isot[:10].replace("-", "")
    # Image-level data (IRSA rows, pid lists) carry no candidate information,
    # so the blind rule allows them on every night (preregistration section 3).
    nights = _date_range(night, last)
    month_files = sorted({irsa_path(root, n) for n in nights})
    import pyarrow.parquet as pq

    rows = []
    for path in month_files:
        if not path.exists():
            continue
        try:
            frame = pq.read_table(path, filters=[("obsjd", ">=", jd_lo - 3), ("obsjd", "<=", jd_hi + 3),
                                                  ("dec", ">=", dec - 4.0), ("dec", "<=", dec + 4.0)]).to_pandas()
        except Exception:
            frame = pq.read_table(path).to_pandas()
        if len(frame) == 0:
            continue
        frame = frame[(frame["obsjd"] >= jd_lo - 3) & (frame["obsjd"] <= jd_hi + 3)]
        jdm = frame["obsjd"].to_numpy(float) + frame["exptime"].to_numpy(float) / 2.0 / 86400.0
        keep = (jdm >= jd_lo) & (jdm <= jd_hi)
        # A quadrant reaches at most ~0.65 deg from its centre; skip the rest before the exact test.
        keep &= angular_sep_arcsec(frame["ra"].to_numpy(float), frame["dec"].to_numpy(float), ra, dec) <= 1.5 * 3600
        frame = frame[keep].reset_index(drop=True)
        for i in range(len(frame)):
            r = frame.iloc[i]
            cra = [r.get(f"ra{k}") for k in range(1, 5)]
            cdec = [r.get(f"dec{k}") for k in range(1, 5)]
            if _point_in_quad(ra, dec, cra, cdec):
                rows.append({"pid": r.get("pid"), "obsjd_mid": float(r["obsjd"] + r["exptime"] / 2.0 / 86400.0),
                             "fid": r.get("fid"), "band": BANDS.get(r.get("fid"), "?"),
                             "maglimit": r.get("maglimit"), "seeing": r.get("seeing"),
                             "field": r.get("field"),
                             "night": Time(float(r["obsjd"]), format="jd", scale="utc").isot[:10].replace("-", "")})
    pid_to_nights: dict = {}
    for n in nights:
        for pid in _night_pids(root, n):
            pid_to_nights.setdefault(pid, []).append(n)
    for row in rows:
        row["in_public_pids"] = row["pid"] in pid_to_nights
        row["pid_nights"] = pid_to_nights.get(row["pid"], [])
        row["dt_days"] = float(row["obsjd_mid"] - jd_mid)
    rows.sort(key=lambda r: (abs(r["dt_days"]), r["obsjd_mid"]))
    cover = pd.DataFrame(rows)
    public = [r for r in rows if r["in_public_pids"]]
    mag = s["magpsf"]
    deeper = [r for r in rows if mag is not None and r["maglimit"] is not None
              and np.isfinite(r["maglimit"]) and float(r["maglimit"]) >= float(mag)
              and r["pid"] != s["pid"]]
    return {
        "window_days": window_days, "n_images_covering": len(rows), "n_in_public_pids": len(public),
        "n_deeper_public_other": sum(1 for r in deeper if r["in_public_pids"]),
        "n_deeper_not_in_public_pids": sum(1 for r in deeper if not r["in_public_pids"]),
        "nights_checked": nights, "rows": cover,
    }


def _date_range(start: str, end: str) -> list[str]:
    d0 = datetime.strptime(start, "%Y%m%d").date()
    d1 = datetime.strptime(end, "%Y%m%d").date()
    return [(d0 + timedelta(days=i)).strftime("%Y%m%d") for i in range((d1 - d0).days + 1)]


# ---------------------------------------------------------------------------
# Cutouts: Fink API, IRSA image service fallback, survey deep images
# ---------------------------------------------------------------------------

CUTOUT_KINDS = ("science", "template", "difference")


def fits_to_png(data: bytes, out_path) -> Path:
    """Render a FITS cutout as a zscale-stretched PNG (first data HDU)."""
    import io

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.io import fits
    from astropy.visualization import ZScaleInterval, ImageNormalize

    with fits.open(io.BytesIO(data)) as hdul:
        array = None
        for hdu in hdul:
            if getattr(hdu, "data", None) is not None and np.ndim(hdu.data) >= 2:
                array = np.asarray(hdu.data, dtype=float)
                break
    if array is None or array.size == 0:
        raise ValueError("no image data in FITS cutout")
    arr = array[0] if array.ndim > 2 else array
    arr = np.where(np.isfinite(arr), arr, np.nan)
    norm = ImageNormalize(arr, interval=ZScaleInterval())
    fig, ax = plt.subplots(figsize=(3.2, 3.2), dpi=150)
    ax.imshow(arr, cmap="gray_r", origin="lower", norm=norm)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    return out_path


def fink_cutout(client: HttpClient, object_id, kind: str, candid=None) -> bytes | None:
    """One Fink PNG (science/template/difference). None when Fink has nothing."""
    payload = {"objectId": str(object_id), "kind": kind.capitalize()}
    if candid is not None:
        payload["candid"] = int(candid)
    try:
        body, meta = client.fetch("fink_cutouts", "POST", f"{FINK_BASE}/cutouts",
                                  data=payload, timeout=120)
    except Exception:
        return None
    if not body.startswith(b"\x89PNG"):
        return None
    return body


def _irsa_paths(cand: dict) -> dict:
    """IBE URLs for the science, difference and reference images of a flash."""
    from astropy.time import Time

    fn = str((cand.get("alert") or {}).get("pdiffimfilename") or "")
    if not fn.startswith("ztf_"):
        return {}
    parts = fn.split("_")
    date_part = parts[1]  # YYYYMMDDHHMMSS
    field = parts[2]
    band = parts[3]
    version = parts[4] if len(parts) > 4 else "o"
    ccd = parts[5] if len(parts) > 5 else ""
    base = f"{IRSA_IBE}/sci/{date_part[:4]}/{date_part[4:6]}{date_part[6:8]}/{date_part[8:]}"
    # The packet names the difference image; the server holds it fpacked
    # (.fz), next to the uncompressed _sciimg.fits (verified against IBE).
    if "_scimrefdiffimg.fits" not in fn:
        return {}
    stem = fn.split("_scimrefdiffimg.fits")[0]
    sci_fn = f"{stem}_sciimg.fits"
    diff_fn = f"{stem}_scimrefdiffimg.fits.fz"
    # ztf_<filefracday>_<field>_<filter>_<ccd>_o_<quadrant>_...
    ccd, quad = parts[4], parts[6]
    ref_fn = f"ztf_{field}_{band}_{ccd}_{quad}_refimg.fits"
    ref_dir = f"{IRSA_IBE}/ref/{int(field) // 1000:03d}/field{field.zfill(6)}/{band}/ccd{ccd[1:]}/{quad}"
    return {"science": f"{base}/{sci_fn}", "difference": f"{base}/{diff_fn}",
            "template": f"{ref_dir}/{ref_fn}",
            "pdiffimfilename": fn, "field": field, "filter": band}


def irsa_cutout(client: HttpClient, cand: dict, kind: str, size_arcsec: float = 40.0) -> bytes | None:
    """One IRSA IBE cutout (FITS bytes), or None."""
    paths = _irsa_paths(cand)
    url = paths.get(kind)
    if not url:
        return None
    s = candidate_summary(cand)
    params = {"center": f"{s['ra']:.6f},{s['dec']:.6f}", "size": f"{size_arcsec}arcsec", "gzip": "false"}
    try:
        body, _meta = client.fetch("irsa_cutouts", "GET", url, params=params, timeout=180)
    except Exception:
        return None
    if not body.startswith(b"SIMPLE"):
        return None
    return body


def fetch_cutouts(client: HttpClient, cand: dict, out_dir) -> dict:
    """Science/template/difference PNGs (Fink first, IRSA fallback) + montage."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    s = candidate_summary(cand)
    result = {"cutouts": {}, "montage": None}
    for kind in CUTOUT_KINDS:
        rel = f"cutout_{kind}.png"
        path = out_dir / rel
        source, note = None, ""
        png = fink_cutout(client, s.get("objectId"), kind, s["candid"]) if s.get("objectId") else None
        if png is not None:
            path.write_bytes(png)
            source = "fink"
        else:
            data = irsa_cutout(client, cand, kind)
            if data is not None:
                try:
                    fits_to_png(data, path)
                    source = "irsa"
                except Exception as exc:
                    note = f"IRSA FITS could not be rendered: {exc}"
            else:
                note = "Fink has no cutout for this objectId and the IRSA service returned none"
        result["cutouts"][kind] = {"file": rel if path.exists() else None, "source": source, "note": note}
    _montage(out_dir, result)
    return result


def _montage(out_dir: Path, result: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.image as mpimg

    panels = [result["cutouts"].get(k) for k in CUTOUT_KINDS]
    if not any(p and p["file"] for p in panels):
        return
    fig, axes = plt.subplots(1, 3, figsize=(9, 3.2))
    for ax, kind, panel in zip(axes, CUTOUT_KINDS, panels):
        ax.set_title(kind)
        ax.set_xticks([])
        ax.set_yticks([])
        if panel and panel["file"] and (out_dir / panel["file"]).exists():
            ax.imshow(mpimg.imread(out_dir / panel["file"]), cmap="gray", interpolation="nearest")
        else:
            ax.text(0.5, 0.5, "no cutout", ha="center", va="center", transform=ax.transAxes)
    path = out_dir / "cutout_montage.png"
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    result["montage"] = "cutout_montage.png"


def survey_links(cand: dict) -> dict:
    """Pan-STARRS / Legacy Survey deep-image links (no download needed)."""
    s = candidate_summary(cand)
    ra, dec = s["ra"], s["dec"]
    return {
        "legacy_cutout_url": f"{LEGACY_JPEG}?{urlencode({'ra': ra, 'dec': dec, 'layer': LEGACY_LAYER, 'pixscale': 0.262, 'size': 96})}",
        "legacy_viewer_url": f"https://www.legacysurvey.org/viewer/?ra={ra}&dec={dec}&layer={LEGACY_LAYER}&zoom=14",
        "ps1_page_url": f"https://ps1images.stsci.edu/cgi-bin/ps1cutouts?ra={ra}&dec={dec}&size=240&output_size=0&red=g&green=r&blue=i&orientation=N",
        "ps1_filenames_url": f"{PS1_FILENAMES}?{urlencode({'ra': ra, 'dec': dec, 'filters': 'gri'})}",
        "note": "PS1 covers delta > -30 deg; the filenames service lists the available stacks.",
    }


def fetch_legacy_cutout(client: HttpClient, cand: dict, out_dir) -> dict:
    """Download the Legacy Survey JPEG cutout (or record why not)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    s = candidate_summary(cand)
    url = survey_links(cand)["legacy_cutout_url"]
    try:
        body, meta = client.fetch("legacy", "GET", url, timeout=120)
    except Exception as exc:
        return {"file": None, "url": url, "note": f"Legacy Survey cutout failed: {exc}"}
    path = out_dir / "legacy_cutout.jpg"
    path.write_bytes(body)
    return {"file": "legacy_cutout.jpg", "url": url, "bytes": len(body),
            "content_type": meta.get("content_type", "")}


# ---------------------------------------------------------------------------
# Gaia DR3 cone (batched, cached)
# ---------------------------------------------------------------------------

GAIA_COLUMNS = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error",
                "pmdec_error", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "ruwe",
                "phot_variable_flag", "in_qso_candidates", "in_galaxy_candidates", "non_single_star"]
GAIA_BATCH = 10


def _gaia_query(positions, radius_arcsec: float = GAIA_QUERY_RADIUS_AS) -> str:
    """One ADQL cone query covering every (ra, dec) in ``positions``."""
    cones = " OR ".join(
        f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(ra)!r},{float(dec)!r},{radius_arcsec / 3600.0!r}))"
        for ra, dec in positions)
    return f"SELECT TOP {500 * len(positions)} {', '.join(GAIA_COLUMNS)} FROM gaiadr3.gaia_source WHERE {cones}"


def _gaia_identity(s: dict, radius_arcsec: float) -> str:
    return f"cone:{s['candid']}:{float(s['ra']):.6f}:{float(s['dec']):.6f}:{radius_arcsec}"


def _gaia_fetch(client: HttpClient, positions, radius_arcsec: float) -> bytes:
    data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable",
            "QUERY": _gaia_query(positions, radius_arcsec)}
    body, _meta = client.fetch("gaia_tap", "POST", f"{GAIA_TAP}/sync", data=data, timeout=180)
    return body


def _gaia_rows(table) -> list[dict]:
    """GAIA_COLUMNS of every row, masked values as None (ESA sends SOURCE_ID in capitals)."""
    name = {c.lower(): c for c in table.colnames}
    return [{c: (None if c not in name or np.ma.is_masked(r[name[c]]) else jsonable(r[name[c]])) for c in GAIA_COLUMNS}
            for r in table]


def prefetch_gaia(client: HttpClient, cands, radius_arcsec: float = GAIA_QUERY_RADIUS_AS) -> None:
    """One TAP query per ``GAIA_BATCH`` uncached candidates, split into the
    per-candidate cache entries :func:`gaia_cone` reads. A failed batch is
    left uncached (gaia_cone then retries that candidate alone)."""
    import io as _io

    from astropy.io.votable import parse

    if client.cache is None:
        return
    todo = [s for s in (candidate_summary(c) for c in cands)
            if client.cache.get("gaia", _gaia_identity(s, radius_arcsec))[0] is None]
    for start in range(0, len(todo), GAIA_BATCH):
        batch = todo[start:start + GAIA_BATCH]
        try:
            body = _gaia_fetch(client, [(s["ra"], s["dec"]) for s in batch], radius_arcsec)
            table = parse(_io.BytesIO(body)).get_first_table().to_table()
        except Exception as exc:
            print(f"gaia batch query failed ({exc}); falling back to single cones", flush=True)
            continue
        for s in batch:
            near = angular_sep_arcsec(np.asarray(table["ra"], float), np.asarray(table["dec"], float),
                                      s["ra"], s["dec"]) <= radius_arcsec
            # JSON, not VOTable: astropy's fast XML writer put stray bytes into about 5% of the files
            client.cache.put("gaia", _gaia_identity(s, radius_arcsec), json.dumps(_gaia_rows(table[near])).encode(),
                             {"service": "gaia", "url": f"{GAIA_TAP}/sync", "batch_size": len(batch)})


def gaia_cone(client: HttpClient, cand: dict, radius_arcsec: float = GAIA_QUERY_RADIUS_AS) -> dict:
    """Gaia DR3 sources within ``radius_arcsec``, propagated to mid-exposure.

    Reads the entry :func:`prefetch_gaia` cached, else queries this cone
    alone. Sources are propagated with their Gaia proper motions to the flash
    epoch; a match is recorded when the propagated (or catalogue) position is
    within ``GAIA_MATCH_RADIUS_AS``.
    """
    s = candidate_summary(cand)
    identity = _gaia_identity(s, radius_arcsec)
    body = None
    if client.cache is not None:
        body, _ = client.cache.get("gaia", identity)
    if body is None:
        body = _gaia_fetch(client, [(s["ra"], s["dec"])], radius_arcsec)
        if client.cache is not None:
            client.cache.put("gaia", identity, body, {"service": "gaia", "url": f"{GAIA_TAP}/sync"})
    if body[:1] == b"[":
        cat = json.loads(body)
    else:
        from astropy.io.votable import parse
        import io as _io

        cat = _gaia_rows(parse(_io.BytesIO(body)).get_first_table().to_table())
    rows = []
    for row in cat:
        row["sep_catalogue_arcsec"] = float(angular_sep_arcsec(row["ra"], row["dec"], s["ra"], s["dec"]))
        row["ra_epoch"], row["dec_epoch"] = _propagate_gaia(row, s["jd_mid"])
        row["sep_epoch_arcsec"] = float(angular_sep_arcsec(row["ra_epoch"], row["dec_epoch"], s["ra"], s["dec"]))
        row["within_5arcsec"] = bool(row["sep_epoch_arcsec"] <= GAIA_MATCH_RADIUS_AS
                                     or row["sep_catalogue_arcsec"] <= GAIA_MATCH_RADIUS_AS)
        row["within_1p5arcsec"] = bool(row["sep_epoch_arcsec"] <= GAIA_EXPLAIN_RADIUS_AS
                                       or row["sep_catalogue_arcsec"] <= GAIA_EXPLAIN_RADIUS_AS)
        rows.append(row)
    rows.sort(key=lambda r: min(r["sep_epoch_arcsec"], r["sep_catalogue_arcsec"]))
    return {"service": "gaia_dr3", "query_radius_arcsec": radius_arcsec,
            "n_sources": len(rows), "sources": jsonable(rows),
            "nearest_sep_epoch_arcsec": rows[0]["sep_epoch_arcsec"] if rows else None,
            "has_within_1p5": any(r["within_1p5arcsec"] for r in rows),
            "has_within_5": any(r["within_5arcsec"] for r in rows),
            "note": "Positions propagated with Gaia proper motions to mid-exposure; "
                    "a catalogue-position match within the same radius also counts "
                    "(guards against a poor proper motion)."}


def _propagate_gaia(row: dict, jd_mid: float):
    """Catalogue (epoch 2016.0) position propagated to jd_mid, degrees."""
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    import astropy.units as u

    ra, dec = row.get("ra"), row.get("dec")
    pmra, pmdec = row.get("pmra"), row.get("pmdec")
    if ra is None or dec is None or pmra is None or pmdec is None:
        return ra, dec
    try:
        c = SkyCoord(float(ra) * u.deg, float(dec) * u.deg, frame="icrs",
                     pm_ra_cosdec=float(pmra) * u.mas / u.yr, pm_dec=float(pmdec) * u.mas / u.yr,
                     obstime=Time(2016.0, format="jyear"))
        c2 = c.apply_space_motion(new_obstime=Time(float(jd_mid), format="jd", scale="utc"))
        return float(c2.ra.deg), float(c2.dec.deg)
    except Exception:
        return ra, dec


# ---------------------------------------------------------------------------
# Solar system (SkyBoT, MPChecker, NEOCP), TNS, IRSA light-curve history
# ---------------------------------------------------------------------------

def skybot_cone(client: HttpClient, cand: dict, radius_arcsec: float = 60.0) -> dict:
    """SkyBoT cone at mid-exposure, Palomar (site 675)."""
    s = candidate_summary(cand)
    params = {"-ep": float(s["jd_mid"]), "-ra": s["ra"], "-dec": s["dec"],
              "-rd": radius_arcsec / 3600.0, "-mime": "json", "-output": "basic",
              "-loc": "675", "-filter": "120"}
    for attempt in range(2):
        try:
            body, _meta = client.fetch("skybot", "GET", SKYBOT_URL, params=params, timeout=120)
        except Exception as exc:
            return {"service": "skybot", "ok": False, "error": str(exc), "objects": []}
        text = body.decode("utf-8", "replace").strip()
        objs = []
        if not text:  # an empty reply (HTTP 204) means no object in the cone
            break
        try:
            objs = json.loads(text)
        except ValueError:
            objs = None
        if isinstance(objs, list):
            break
        # errors come back as HTTP 200 with a status object: do not keep them
        client.forget("skybot", "GET", SKYBOT_URL, params=params)
        if attempt:
            return {"service": "skybot", "ok": False, "objects": [], "error": f"SkyBoT error reply: {text[:160]}"}
    out = []
    for o in objs:
        row = {str(k): v for k, v in dict(o).items()}
        row["sep_arcsec"] = row.get("d (arcsec)")
        out.append(jsonable(row))
    out.sort(key=lambda r: (r.get("sep_arcsec") is None, r.get("sep_arcsec") or 1e9))
    return {"service": "skybot", "ok": True, "query_radius_arcsec": radius_arcsec,
            "n_objects": len(out), "objects": out,
            "nearest_sep_arcsec": out[0].get("sep_arcsec") if out else None,
            "within_10arcsec": [o for o in out if isinstance(o.get("sep_arcsec"), (int, float))
                                and o["sep_arcsec"] <= 10.0]}


_MP_ROW_RE = re.compile(
    r"^(?P<name>.*?)\s+(?P<rh>\d{2}) (?P<rm>\d{2}) (?P<rs>\d{2}\.\d)\s+"
    r"(?P<dd>[+-]\d{2}) (?P<dm>\d{2}) (?P<ds>\d{2})\s+(?P<rest>.*)$")


def _mpchecker_rows(text: str) -> list[dict]:
    """MPChecker <pre> rows: designation, J2000 RA/Dec, then V/offsets/motion."""
    rows = []
    for line in text.splitlines():
        m = _MP_ROW_RE.match(line.strip())
        if not m:
            continue
        sign = -1.0 if m["dd"].startswith("-") else 1.0
        rows.append({"designation": m["name"].strip(),
                     "ra_deg": (int(m["rh"]) + int(m["rm"]) / 60.0 + float(m["rs"]) / 3600.0) * 15.0,
                     "dec_deg": sign * (abs(int(m["dd"])) + int(m["dm"]) / 60.0 + int(m["ds"]) / 3600.0),
                     "details": " ".join(m["rest"].split())})
    return rows


def mpchecker(client: HttpClient, cand: dict, radius_arcmin: float = 2.0) -> dict:
    """MPC MPChecker around the position at mid-exposure (Palomar 675)."""
    from astropy.time import Time

    s = candidate_summary(cand)
    dt = Time(s["jd_mid"], format="jd", scale="utc").datetime
    day = dt.day + (dt.hour + dt.minute / 60.0 + dt.second / 3600.0) / 24.0
    ra_s, dec_s = sexagesimal(s["ra"], s["dec"])
    data = {"year": dt.year, "month": dt.month, "day": f"{day:.2f}", "which": "pos",
            "ra": ra_s, "decl": dec_s, "TextArea": "", "radius": str(radius_arcmin),
            "limit": "24.0", "oc": "675", "sort": "d", "mot": "h", "tmot": "s",
            "pdes": "u", "needed": "f", "ps": "n", "type": "p"}
    try:
        body, _meta = client.fetch("mpchecker", "POST", MPCHECKER_URL, data=data, timeout=180)
    except Exception as exc:
        return {"service": "mpchecker", "ok": False, "error": str(exc), "objects": []}
    text = body.decode("utf-8", "replace")
    rows = _mpchecker_rows(text)
    if not rows and "No known minor planets" not in text:
        client.forget("mpchecker", "POST", MPCHECKER_URL, data=data)  # an error page must not stay cached
        return {"service": "mpchecker", "ok": False, "objects": [],
                "error": "MPChecker reply holds neither object rows nor 'No known minor planets'"}
    out = []
    for r in rows:
        sep = float(angular_sep_arcsec(r["ra_deg"], r["dec_deg"], s["ra"], s["dec"]))
        out.append({**r, "sep_arcsec": sep})
    out.sort(key=lambda r: r["sep_arcsec"])
    return {"service": "mpchecker", "ok": True, "query_radius_arcmin": radius_arcmin,
            "n_objects": len(out), "objects": out,
            "nearest_sep_arcsec": out[0]["sep_arcsec"] if out else None,
            "within_10arcsec": [o for o in out if o["sep_arcsec"] <= 10.0],
            "raw_note": "positions are quick-look (nearest-epoch elements), see MPC page"}


def neocp_list(client: HttpClient, cand: dict) -> dict:
    """MPC unconfirmed-object (NEOCP) list, for flashes in the last 30 days."""
    s = candidate_summary(cand)
    from astropy.time import Time

    age_days = float(Time.now().jd - s["jd_mid"])
    if age_days > NEOCP_RECENT_DAYS:
        return {"service": "neocp", "ok": False, "checked": False,
                "note": f"flash is {age_days:.0f} d old: the live NEOCP list only holds current "
                        "candidates, so the check does not apply (MPChecker covers its date).",
                "objects_within_1deg": []}
    try:
        body, _meta = client.fetch("neocp", "GET", NEOCP_URL, timeout=120)
    except Exception as exc:
        return {"service": "neocp", "ok": False, "checked": True, "error": str(exc),
                "objects_within_1deg": []}
    text = body.decode("utf-8", "replace")
    rows = []
    try:
        from astropy.coordinates import SkyCoord
        import astropy.units as u

        for line in text.splitlines():
            parts = line.split()
            # neocp.txt: designation score year month day.d RA(hours) Dec(deg) V ...
            if len(parts) < 8:
                continue
            try:
                ra_deg, dec_deg = float(parts[5]) * 15.0, float(parts[6])
            except ValueError:
                continue
            sep = float(angular_sep_arcsec(ra_deg, dec_deg, s["ra"], s["dec"]))
            if sep <= 3600.0:
                rows.append({"designation": parts[0], "ra_deg": ra_deg,
                             "dec_deg": dec_deg, "sep_arcsec": sep, "line": line.strip()[:200]})
    except Exception:
        pass
    return {"service": "neocp", "ok": True, "checked": True, "url": NEOCP_URL,
            "n_listed": len(text.splitlines()), "objects_within_1deg": rows,
            "note": "NEOCP positions are at the list epoch, magnetic north; a match "
                    "needs an orbit, not a position coincidence."}


def tns_search(client: HttpClient, cand: dict, radius_arcsec: float = 5.0) -> dict:
    """Transient Name Server cone search at the position."""
    s = candidate_summary(cand)
    api_key = os.environ.get("TNS_API_KEY", "")
    bot_id = os.environ.get("TNS_BOT_ID", "")
    bot_name = os.environ.get("TNS_BOT_NAME", "")
    if api_key and bot_id and bot_name:
        marker = f"api_key={api_key};tns_id={bot_id};tns_name={bot_name}"
        try:
            body, _meta = client.fetch("tns", "POST", "https://www.wis-tns.org/api/get/search",
                                       data={"jsondata": json.dumps({
                                           "ra": s["ra"], "dec": s["dec"], "radius": radius_arcsec,
                                           "radius_units": "arcsec", "num": 10})},
                                       headers={"tns_marker": marker}, timeout=60)
        except Exception as exc:
            return {"service": "tns", "ok": False, "error": str(exc), "objects": [], "route": "api"}
        try:
            data = json.loads(body.decode("utf-8", "replace"))
            hits = data.get("data") or {}
            objs = hits.get("results", []) if isinstance(hits, dict) else hits
            if not isinstance(objs, list):
                objs = [objs]
            return {"service": "tns", "ok": True, "route": "api", "objects": jsonable(objs)}
        except Exception as exc:
            return {"service": "tns", "ok": False, "error": f"unparsable TNS reply: {exc}", "objects": []}
    params = {"ra": s["ra"], "decl": s["dec"], "radius": radius_arcsec,
              "coords_unit": "arcsec", "format": "csv"}
    try:
        body, _meta = client.fetch("tns_public", "GET", TNS_SEARCH_URL, params=params, timeout=60)
    except Exception as exc:
        return {"service": "tns", "ok": False, "route": "public", "error": str(exc), "objects": []}
    text = body.decode("utf-8", "replace")
    objs = []
    try:
        from astropy.coordinates import SkyCoord
        import astropy.units as u

        lines = [ln for ln in text.splitlines() if ln.strip()]
        if not lines or not lines[0].lstrip().startswith('"ID"'):
            return {"service": "tns", "ok": False, "route": "public", "objects": [],
                    "error": "TNS public search did not return its CSV (blocked or changed page)"}
        if len(lines) > 1:
            header = next(__import__("csv").reader([lines[0]]))
            for ln in lines[1:]:
                vals = next(__import__("csv").reader([ln]))
                row = dict(zip(header, vals))
                try:
                    c = SkyCoord(f"{row.get('RA','')} {row.get('DEC','')}", unit=(u.hourangle, u.deg))
                    row["sep_arcsec"] = float(angular_sep_arcsec(float(c.ra.deg), float(c.dec.deg), s["ra"], s["dec"]))
                except Exception:
                    row["sep_arcsec"] = None
                objs.append(jsonable(row))
    except Exception:
        objs = []
    return {"service": "tns", "ok": True, "route": "public search (no API credentials set)",
            "objects": objs, "n_objects": len(objs)}


def irsa_lightcurve(client: HttpClient, cand: dict, radius_arcsec: float = 5.0) -> dict:
    """IRSA ZTF DR detection history within ``radius_arcsec`` (forced-photometry
    *history* summary: distinct objects, epochs, magnitudes -- per-visit forced
    magnitudes need an IRSA account and are not fetched here)."""
    s = candidate_summary(cand)
    if client.cache is not None:  # batch answer from prefetch_dossiers.py (IRSA TAP objects table)
        body, meta = client.cache.get("irsa_objects", str(s["candid"]))
        if body is not None:
            objs = sorted(json.loads(body), key=lambda o: o["min_sep_arcsec"])
            return {"service": "irsa_objects", "ok": True, "n_epochs": sum(o["n_epochs"] for o in objs),
                    "n_objects": len(objs), "objects": objs[:20],
                    "note": f"{meta['table']}: number of DR epochs per object (n_good: unflagged ones); "
                            "a persistent source at the position shows up here."}
    params = {"POS": f"CIRCLE {s['ra']} {s['dec']} {radius_arcsec/3600.0}", "FORMAT": "CSV"}
    try:
        body, _meta = client.fetch("irsa_lightcurves", "GET", IRSA_LC_URL, params=params, timeout=180)
    except Exception as exc:
        return {"service": "irsa_lc", "ok": False, "error": str(exc), "n_epochs": 0}
    import io as _io

    try:
        df = pd.read_csv(_io.BytesIO(body))
    except Exception as exc:
        return {"service": "irsa_lc", "ok": False, "error": f"unparsable light-curve CSV: {exc}", "n_epochs": 0}
    if len(df) == 0 or "oid" not in df.columns:
        return {"service": "irsa_lc", "ok": True, "n_epochs": 0, "n_objects": 0, "objects": []}
    df["sep_arcsec"] = angular_sep_arcsec(df["ra"].to_numpy(float), df["dec"].to_numpy(float), s["ra"], s["dec"])
    objs = []
    for oid, grp in df.groupby("oid"):
        objs.append({"oid": int(oid), "n_epochs": int(len(grp)),
                     "min_sep_arcsec": float(grp["sep_arcsec"].min()),
                     "mag_min": float(grp["mag"].min()) if "mag" in grp else None,
                     "mag_median": float(grp["mag"].median()) if "mag" in grp else None,
                     "jd_min": float(grp["hjd"].min()) if "hjd" in grp else None,
                     "jd_max": float(grp["hjd"].max()) if "hjd" in grp else None})
    objs.sort(key=lambda o: o["min_sep_arcsec"])
    return {"service": "irsa_lc", "ok": True, "n_epochs": int(len(df)), "n_objects": len(objs),
            "objects": objs[:20],
            "note": "DR detection history (not forced photometry); a persistent source at "
                    "the position shows up here."}


# ---------------------------------------------------------------------------
# Satellite nearest miss (satmatch), shadow depth, Moon, movers, streaks
# ---------------------------------------------------------------------------

_SATCAT_NAMES: dict | None = None


def _satcat_names(root: Path | None) -> dict:
    global _SATCAT_NAMES
    if _SATCAT_NAMES is not None:
        return _SATCAT_NAMES
    _SATCAT_NAMES = {}
    if root is not None:
        import gzip

        candidates = sorted((Path(root) / "data" / "tle").glob("satcat_*.json.gz"))
        if candidates:
            try:
                with gzip.open(candidates[-1], "rt", errors="replace") as fh:
                    for entry in json.load(fh):
                        try:
                            _SATCAT_NAMES[int(entry.get("NORAD_CAT_ID", entry.get("norad_cat_id", -1)))] = \
                                entry.get("OBJECT_NAME", entry.get("object_name", ""))
                        except Exception:
                            continue
            except Exception:
                _SATCAT_NAMES = {}
    return _SATCAT_NAMES


def satellite_nearest_miss(root: Path, cand: dict, tle_dir=None) -> dict:
    """Closest catalogued objects during the exposure, by altitude class.

    Uses ``satmatch`` propagation over the exposure (start/mid/end) with the
    TLE snapshot as of mid-exposure. Reports the best object overall and the
    best per altitude class (smallest d_x + d_a), each judged against the
    Amendment-1 thresholds (DX/DA by class, TLE age <= 14 d), plus the
    nearest GEO object by closest-point angle. This is the dossier's own
    check; it does not rely on the night's satlabel verdict.
    """
    import satmatch
    from tle_store import TLEStore

    s = candidate_summary(cand)
    jd_start = float(s["jd"])
    exptime_s = float(s["exptime_s"] or 30.0)
    jd_mid = float(s["jd_mid"])
    idle = {"DX_MAX_ARCSEC": {"GEO": 7.6, "MEO": 31.8, "LEO": 88.1},
            "DA_MAX_ARCSEC": {"GEO": 49.0, "MEO": 82.0, "LEO": 580.0}}
    try:
        from run_satlabel import DX_MAX_ARCSEC, DA_MAX_ARCSEC, alt_class
        thresholds = {"DX_MAX_ARCSEC": dict(DX_MAX_ARCSEC), "DA_MAX_ARCSEC": dict(DA_MAX_ARCSEC)}
    except Exception:
        thresholds, alt_class = idle, (lambda a: "LEO" if a < 2000 else ("MEO" if a < 35000 else "GEO"))
    store = TLEStore(Path(tle_dir) if tle_dir else Path(root) / "data" / "tle_snapshots")
    matcher = satmatch.ExposureMatcher.from_store(store, jd_mid)
    names = _satcat_names(Path(root))
    times = jd_start + np.array([0.0, 0.5 * exptime_s, exptime_s]) / 86400.0
    track = satmatch.propagate_tracks(matcher.satrec_array, matcher.norad_ids, times)
    fu = satmatch.radec_to_unit(np.array([s["ra"]]), np.array([s["dec"]]))
    dx, da, frac, angc = satmatch.segment_distances(fu, track.unit)
    dx, da, angc = dx[0] * 3600.0, da[0] * 3600.0, angc[0] * 3600.0
    geo_r = np.linalg.norm(track.geo_r_km, axis=-1)
    alt_km = geo_r[:, 1] - 6371.0
    age = jd_mid - np.asarray(matcher.tle_epoch_jd, dtype=float)
    classes = np.array([alt_class(a) for a in alt_km], dtype=object)
    frame = pd.DataFrame({"norad_id": np.asarray(matcher.norad_ids, dtype=np.int64),
                          "d_x_arcsec": dx, "d_a_arcsec": da, "ang_closest_arcsec": angc,
                          "altitude_km": alt_km, "tle_age_days": age, "sat_class": classes})
    frame = frame[np.isfinite(frame["d_x_arcsec"]) & np.isfinite(frame["d_a_arcsec"])]
    frame["score"] = frame["d_x_arcsec"] + frame["d_a_arcsec"]

    def describe(row, note=""):
        cls = str(row["sat_class"])
        ok = bool(row["d_x_arcsec"] <= thresholds["DX_MAX_ARCSEC"].get(cls, np.inf)
                  and row["d_a_arcsec"] <= thresholds["DA_MAX_ARCSEC"].get(cls, np.inf)
                  and 0.0 <= row["tle_age_days"] <= 14.0)
        return {"norad_id": int(row["norad_id"]), "name": names.get(int(row["norad_id"]), ""),
                "sat_class": cls, "d_x_arcsec": float(row["d_x_arcsec"]),
                "d_a_arcsec": float(row["d_a_arcsec"]),
                "ang_closest_arcsec": float(row["ang_closest_arcsec"]),
                "altitude_km": float(row["altitude_km"]), "tle_age_days": float(row["tle_age_days"]),
                "dx_threshold_arcsec": thresholds["DX_MAX_ARCSEC"].get(cls),
                "da_threshold_arcsec": thresholds["DA_MAX_ARCSEC"].get(cls),
                "matches": ok, "note": note}

    def best(sub):
        if len(sub) == 0:
            return None
        return describe(sub.loc[sub["score"].idxmin()])

    overall = best(frame)
    per_class = {cls: best(frame[frame["sat_class"] == cls]) for cls in ("LEO", "MEO", "GEO")}
    geo = frame[frame["sat_class"] == "GEO"]
    nearest_geo = describe(geo.loc[geo["ang_closest_arcsec"].idxmin()], "nearest GEO by closest-point angle") if len(geo) else None
    matched = overall is not None and overall["matches"]
    return {"service": "satmatch", "ok": True, "exptime_s": exptime_s, "jd_start": jd_start,
            "jd_mid": jd_mid, "n_objects_propagated": int(len(frame)),
            "thresholds_dx_arcsec": thresholds["DX_MAX_ARCSEC"],
            "thresholds_da_arcsec": thresholds["DA_MAX_ARCSEC"],
            "best_overall": overall, "best_per_class": per_class,
            "nearest_geo": nearest_geo, "matches": bool(matched),
            "near_miss": bool(overall is not None and not matched
                              and overall["d_x_arcsec"] <= 5 * (thresholds["DX_MAX_ARCSEC"].get(overall["sat_class"], np.inf) or 0)
                              and overall["d_a_arcsec"] <= 5 * (thresholds["DA_MAX_ARCSEC"].get(overall["sat_class"], np.inf) or 0)),
            "note": "Amendment-1 thresholds per altitude class; TLE as of mid-exposure, age <= 14 d."}


SHADOW_RADII = SHADOW_RADII_KM


def shadow_depth(cand: dict, radii_km=SHADOW_RADII_KM) -> dict:
    """Geocentric angle and umbra depth (km) per radius, plus the DFS margin."""
    import shadow_indep

    s = candidate_summary(cand)
    out = {"radii": {}, "jd_mid": s["jd_mid"], "ra": s["ra"], "dec": s["dec"]}
    for radius in radii_km:
        res = shadow_indep.shadow_state(s["ra"], s["dec"], s["jd_mid"], orbit_radius_km=float(radius))
        state = str(np.atleast_1d(res.state)[0])
        out["radii"][str(int(radius))] = {
            "orbit_radius_km": float(radius), "state": state,
            "ang_geocentric_deg": float(np.atleast_1d(res.ang_geocentric_deg)[0]),
            "depth_umbra_km": float(np.atleast_1d(res.depth_umbra_km)[0]),
            "axial_km": float(np.atleast_1d(res.axial_km)[0]),
            "rho_km": float(np.atleast_1d(res.rho_km)[0]),
        }
    primary = out["radii"].get("42164")
    if primary is not None:
        try:
            _u, sun_dist, _e = cov._sun_of_date(np.array([s["jd_mid"]]))
            edge = float(cov._umbra_edge_half_angle_deg(cov.PRIMARY_RADIUS_KM, np.asarray(sun_dist, float))[0])
        except Exception:
            edge = None
        angle = primary["ang_geocentric_deg"]
        margin = (edge - angle) if edge is not None else None
        out["geocentric_angle_42164_deg"] = angle
        out["umbra_edge_42164_deg"] = edge
        out["dfs_margin_deg"] = margin
        out["in_dfs_42164"] = bool(margin is not None and margin >= cov.DFS_MARGIN_DEG)
        out["in_umbra_42164"] = bool(primary["state"] == "umbra")
        out["depth_umbra_km_42164"] = primary["depth_umbra_km"]
    return out


def image_quality(root: Path, cand: dict) -> dict:
    """IRSA infobits plus the alert count of the flash's image against the
    median image of the night (subtraction failures flood an image)."""
    import pyarrow.parquet as pq

    img = cand.get("image") or {}
    infobits = img.get("infobits")
    out = {"infobits": infobits, "infobits_bad": infobits not in (None, 0),
           "n_alerts_image": None, "n_alerts_night_median": None}
    path = Path(root) / "data" / "alerts" / str(cand["night"]) / "pids.parquet"
    if path.exists():
        pids = pq.read_table(path, columns=["pid", "n_alerts"]).to_pandas()
        own = pids.loc[pids["pid"] == cand["alert"].get("pid"), "n_alerts"]
        out["n_alerts_image"] = int(own.iloc[0]) if len(own) else None
        out["n_alerts_night_median"] = float(pids["n_alerts"].median()) if len(pids) else None
    return out


def moon_info(cand: dict) -> dict:
    """Moon separation, illumination and altitude at mid-exposure (astropy)."""
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
    from astropy.time import Time
    import astropy.units as u

    s = candidate_summary(cand)
    t = Time(s["jd_mid"], format="jd", scale="utc")
    loc = EarthLocation.from_geodetic(lon=-116.8650 * u.deg, lat=33.3563 * u.deg, height=1712 * u.m)
    target = SkyCoord(s["ra"] * u.deg, s["dec"] * u.deg, frame="icrs")
    moon = get_body("moon", t, loc)
    # Separations must be taken in the Moon's own (observer-centred) frame:
    # moon.icrs is the direction from the solar-system barycentre, which for
    # the Moon is roughly the anti-solar point whatever its real position.
    sep = float(moon.separation(target).deg)
    elong = float(moon.separation(get_sun(t)).deg)
    illum = 0.5 * (1.0 - np.cos(np.radians(elong)))
    alt = float(moon.transform_to(AltAz(obstime=t, location=loc)).alt.deg)
    phase_angle = 180.0 - elong
    return {"sep_deg": sep, "elongation_deg": elong, "illumination_frac": float(illum),
            "phase_angle_deg": float(phase_angle), "altitude_deg": alt,
            "note": "illumination from the Sun-Moon elongation (geometric)."}


MOVER_COLS = ["candid", "ra", "dec", "jd", "magpsf", "pid"]


def night_movers(root: Path, night: str, targets: pd.DataFrame) -> pd.DataFrame | None:
    """movers.label_movers for ``targets`` against the night's loose one-off pool,
    or None without a oneoff table. Only pool rows a target could be linked with
    (within the fastest rate times the night's time span) are passed on: every
    member of a pair or tracklet of a target is that close to it, and the whole
    pool of a dense night takes many minutes."""
    import movers
    import pyarrow.parquet as pq
    from scipy.spatial import cKDTree

    path = Path(root) / "data" / "alerts" / night / "oneoff.parquet"
    if not path.exists():
        return None
    pool = pq.read_table(path, columns=MOVER_COLS).to_pandas().dropna(subset=["ra", "dec", "jd"])
    span_d = float(pool["jd"].max() - pool["jd"].min()) if len(pool) else 0.0
    reach = np.radians(min(movers.MoverParams().rate_max_deg_day * span_d, 180.0))
    if len(pool):
        tree = cKDTree(movers._unit_vectors(pool["ra"].to_numpy(float), pool["dec"].to_numpy(float)))
        near = tree.query_ball_point(
            movers._unit_vectors(targets["ra"].to_numpy(float), targets["dec"].to_numpy(float)),
            2.0 * np.sin(reach / 2.0) + 1e-9)
        pool = pool.iloc[sorted(set().union(*near))]
    return movers.label_movers(targets[MOVER_COLS], partners=pool)


def mover_result(root: Path, cand: dict) -> dict:
    """Mover label: from the flash row, else computed on the night's pool."""
    flash = cand.get("flash") or {}
    if "mover_label" in flash and flash.get("mover_label") is not None:
        return {"source": "flash_table",
                "label": str(flash.get("mover_label") or ""),
                "n_partners": flash.get("mover_n_partners"),
                "n_epochs": flash.get("mover_n_epochs"),
                "rate_deg_day": flash.get("mover_rate_deg_day"),
                "dt_h": flash.get("mover_dt_h"),
                "partner_candids": str(flash.get("mover_partner_candids") or ""),
                "resid_arcsec": flash.get("mover_resid_arcsec")}
    alert = dict(cand["alert"])
    alert.setdefault("pid", None)
    night = str(cand["night"])
    target = pd.DataFrame([{k: alert.get(k) for k in MOVER_COLS}])
    lab = night_movers(root, night, target)
    if lab is None:
        return {"source": "none", "label": "", "note": f"no oneoff table for night {night}"}
    row = lab.iloc[0] if len(lab) else {}
    return {"source": "computed_same_night",
            "label": str(row.get("mover_label") or ""),
            "n_partners": jsonable(row.get("mover_n_partners")),
            "n_epochs": jsonable(row.get("mover_n_epochs")),
            "rate_deg_day": jsonable(row.get("mover_rate_deg_day")),
            "dt_h": jsonable(row.get("mover_dt_h")),
            "partner_candids": str(row.get("mover_partner_candids") or ""),
            "resid_arcsec": jsonable(row.get("mover_resid_arcsec"))}


def streak_info(cand: dict) -> dict:
    """Point-like shape test data (elongation, FWHM ratio) from the packet."""
    alert = cand["alert"]
    img = cand.get("image") or {}
    seeing_px = (img.get("seeing") or 0) / 1.01 if img.get("seeing") else None
    fwhm = alert.get("fwhm")
    ratio = (float(fwhm) / seeing_px) if (fwhm is not None and seeing_px) else (alert.get("fwhm_ratio") or None)
    elong = alert.get("elong")
    streak = bool(elong is not None and float(elong) > 1.5) or bool(ratio is not None and not (0.6 <= float(ratio) <= 1.6))
    return {"elong": elong, "fwhm_px": fwhm, "seeing_px": seeing_px, "fwhm_ratio": ratio,
            "is_streak_like": streak,
            "note": "C5 point-like window (Amendment 2: 0.6-1.6 x seeing, elong <= 1.5)."}


def same_exposure_trains(flashes: pd.DataFrame, target_candids, min_points: int = SAME_EXPOSURE_TRAIN_MIN) -> dict:
    """Unexplained flashes (>=3) in one exposure on one great circle within 5".

    ``flashes`` is the flash-level table (or, failing that, the unexplained
    survivors); exposures are grouped by (night, jd rounded to 1e-6 d).
    Returns {candid: (n_in_train, train_size)}. Exposures with more than
    SAME_EXPOSURE_TRAIN_EXTREME_MAX unexplained flashes are skipped and
    reported under ``skipped_exposures`` (the finder is O(N^2)).
    """
    import tracklets

    out: dict[int, tuple] = {}
    skipped = []
    if flashes is None or "group" not in getattr(flashes, "columns", []):
        return {"labels": {}, "skipped_exposures": skipped, "n_exposures_checked": None}
    sub = flashes[flashes["group"] == "unexplained"].copy() if len(flashes) else flashes
    if len(sub) == 0:
        return {"labels": {}, "skipped_exposures": skipped, "n_exposures_checked": 0}
    sub["_jd_key"] = np.round(pd.to_numeric(sub["jd"], errors="coerce").to_numpy(float) * 1e6) / 1e6
    # Exposures are independent: only those holding a target can label one.
    targets = {int(c) for c in target_candids}
    sub = sub[sub["_jd_key"].isin(sub.loc[sub["candid"].isin(targets), "_jd_key"])]
    checked = 0
    for (night, jd_key), grp in sub.groupby(["night", "_jd_key"], sort=False):
        if len(grp) < min_points:
            continue
        if len(grp) > SAME_EXPOSURE_TRAIN_EXTREME_MAX:
            skipped.append((str(night), float(jd_key), int(len(grp))))
            continue
        checked += 1
        labels = tracklets.find_tracklets(
            grp["ra"].to_numpy(float), grp["dec"].to_numpy(float),
            min_points=min_points, circle_tol_arcsec=5.0, refine_tol_arcsec=1.0)
        candids = grp["candid"].to_numpy()
        for lab in np.unique(labels[labels >= 0]):
            members = candids[labels == lab]
            for c in members:
                out[int(c)] = (int(np.sum(labels == lab)), int(lab))
        for c in candids[labels < 0]:
            out.setdefault(int(c), (0, -1))
    for c in target_candids:
        out.setdefault(int(c), (0, -1))
    return {"labels": out, "skipped_exposures": skipped, "n_exposures_checked": checked}


# ---------------------------------------------------------------------------
# "Ways to explain it away" checklist and evidence tier
# ---------------------------------------------------------------------------

HARD_STATUSES = {"explains", "hard_explains"}
LIKELY_STATUSES = {"likely", "probable_explains"}
PATTERN_STATUSES = {"pattern"}


def _item(key, label, status, evidence, remedy=""):
    return {"key": key, "label": label, "status": status,
            "evidence": evidence, "remedy": remedy}


def _num_or_none(value):
    try:
        v = float(value)
    except Exception:
        return None
    return v if np.isfinite(v) else None


def _is_own_tns_report(obj: dict, jd) -> bool:
    """True when an unclassified TNS entry was discovered at this flash's own exposure time."""
    from astropy.time import Time

    when = obj.get("Discovery Date (UT)")
    if jd is None or not when or str(obj.get("Obj. Type") or "").strip():
        return False
    try:
        return abs(Time(str(when), scale="utc").jd - float(jd)) < 2.0 / 1440.0
    except ValueError:
        return False


def build_checklist(ev: dict) -> list[dict]:
    """Each item: key/label/status/evidence/remedy. Status vocabulary:
    explains (checked, this is the cause), likely (checked, probably the
    cause), inconclusive (checked, cannot decide), excluded (checked, ruled
    out), not_checked (with the reason in evidence)."""
    alert = ev.get("candidate", {}).get("alert", {})
    flash = ev.get("candidate", {}).get("flash") or {}
    sat = ev.get("satellite") or {}
    mov = ev.get("mover") or {}
    gaia = ev.get("gaia") or {}
    skybot = ev.get("skybot") or {}
    mp = ev.get("mpchecker") or {}
    neo = ev.get("neocp") or {}
    tns = ev.get("tns") or {}
    lc = ev.get("lightcurve") or {}
    neigh = ev.get("neighbours_5arcsec")
    neigh = pd.DataFrame() if neigh is None else neigh
    neigh15 = ev.get("neighbours_1p5arcsec")
    neigh15 = pd.DataFrame() if neigh15 is None else neigh15
    covr = ev.get("coverage") or {}
    streak = ev.get("streak") or {}
    train = ev.get("same_exposure_train") or {}
    moon = ev.get("moon") or {}
    s = ev.get("summary") or {}
    items = []

    ssdist = _num_or_none(alert.get("ssdistnr"))
    ssn = alert.get("ssnamenr")
    if ssdist is not None and 0 <= ssdist <= 10:
        items.append(_item("known_asteroid_alert", "Known asteroid (alert ssdistnr/ssnamenr)",
                           "explains", f"ssdistnr={ssdist:.1f} arcsec, ssnamenr={ssn!r} (alert-time label).",
                           "none: catalogued object at the position."))
    elif ssdist is None:
        items.append(_item("known_asteroid_alert", "Known asteroid (alert ssdistnr/ssnamenr)",
                           "not_checked", "alert carries no ssdistnr."))
    else:
        items.append(_item("known_asteroid_alert", "Known asteroid (alert ssdistnr/ssnamenr)",
                           "excluded", f"alert ssdistnr={ssdist:.1f} arcsec (> 10 arcsec) or sentinel."))
    ast = (ev.get("candidate", {}).get("astlabel") or {})
    if ast.get("asteroid_now"):
        items.append(_item("known_asteroid_catalogue_now", "Known asteroid (current catalogue)",
                           "explains", f"asteroid_now=True ({ast.get('ssdistnr_arcsec', '')} arcsec to the nearest "
                                       f"catalogued object at mid-exposure)."))
    elif ast:
        items.append(_item("known_asteroid_catalogue_now", "Known asteroid (current catalogue)",
                           "excluded", "asteroid_now=False (run_astlabel.py, today's MPCORB+comets)."))
    else:
        items.append(_item("known_asteroid_catalogue_now", "Known asteroid (current catalogue)",
                           "not_checked", "no asteroid label file for this night."))
    sb = skybot.get("within_10arcsec") if skybot.get("ok") else None
    mp10 = mp.get("within_10arcsec") if mp.get("ok") else None

    def _solar_note(name, r):
        if not r.get("ok"):
            return f"{name} no answer ({r.get('error', 'not run')})"
        near = r.get("nearest_sep_arcsec")
        return f"{name}: " + ("no object returned" if near is None else f"nearest {near:.1f} arcsec")

    note = f"{_solar_note('SkyBoT', skybot)}; {_solar_note('MPChecker', mp)}."
    if flash.get("horizons_moon"):  # Neptune satellites on dates SkyBoT does not cover (src/neptune_moons.py)
        items.append(_item("solar_system_catalogue", "Solar-system object (SkyBoT, MPChecker)", "explains",
                           f"Within 10 arcsec: {flash['horizons_moon']}. JPL Horizons: "
                           f"{flash['horizons_moon_sep_arcsec']} arcsec; SkyBoT has no ephemeris for this date."))
    elif sb or mp10:
        names = [str(o.get("Name", "?")) for o in (sb or [])] + [str(o.get("designation", "?")) for o in (mp10 or [])]
        items.append(_item("solar_system_catalogue", "Known Solar System object (SkyBoT/MPChecker)",
                           "explains", f"Within 10 arcsec: {', '.join(names)}. {note}"))
    elif skybot.get("ok") or mp.get("ok"):
        items.append(_item("solar_system_catalogue", "Known Solar System object (SkyBoT/MPChecker)",
                           "excluded", f"No object within 10 arcsec. {note}"))
    else:
        items.append(_item("solar_system_catalogue", "Known Solar System object (SkyBoT/MPChecker)",
                           "not_checked", note))
    items.append(_item("neocp_unconfirmed", "Unconfirmed object (MPC NEOCP list)",
                       "not_checked" if not (neo.get("checked") and neo.get("ok")) else ("inconclusive" if neo.get("objects_within_1deg") else "excluded"),
                       neo.get("note") or (f"{len(neo.get('objects_within_1deg', []))} listed candidate(s) within 1 deg."
                                            if neo.get("objects_within_1deg") else "no NEOCP candidate within 1 deg.")))
    lab = str(mov.get("label") or "")
    if lab == "tracklet":
        items.append(_item("uncatalogued_mover", "Uncatalogued moving object (mover tracklet, >=3 epochs)",
                           "inconclusive", f"tracklet: rate {mov.get('rate_deg_day')} deg/day over {mov.get('dt_h')} h, "
                                     f"max resid {mov.get('resid_arcsec')} arcsec; partners {mov.get('partner_candids')}. "
                                     "Probably an uncatalogued asteroid, but about half of tracklet-labelled unexplained "
                                     "flashes are false (docs/movers.md): proposes Tier 2 at low priority, not 'explained'."))
    elif lab == "pair":
        items.append(_item("uncatalogued_mover", "Uncatalogued moving object (mover pair)",
                           "inconclusive", f"pair only (rate {mov.get('rate_deg_day')} deg/day); the pair label's false rate "
                                           "is large and region-dependent (docs/movers.md), so it cannot explain a flash."))
    else:
        items.append(_item("uncatalogued_mover", "Uncatalogued moving object (mover tracklet, >=3 epochs)",
                           "excluded", f"no same-night partner link ({mov.get('source')})."))
    best = sat.get("best_overall") or {}
    sl = ev.get("candidate", {}).get("satlabel") or {}
    if sat.get("matches"):
        items.append(_item("catalogue_satellite", "Catalogued satellite / debris (satmatch nearest miss)",
                           "explains", f"NORAD {best.get('norad_id')} ({best.get('name') or '?'}, {best.get('sat_class')}): "
                                       f"d_x={best.get('d_x_arcsec')} arcsec, d_a={best.get('d_a_arcsec')} arcsec within the "
                                       f"{best.get('sat_class')} thresholds, TLE age {best.get('tle_age_days')} d."))
    elif sl.get("satellite_match"):
        items.append(_item("catalogue_satellite", "Catalogued satellite / debris (satmatch nearest miss)",
                           "explains", f"night satlabel flags a {sl.get('sat_class')} match "
                                       f"(d_x={sl.get('d_x_arcsec')}, d_a={sl.get('d_a_arcsec')})."))
    elif sat.get("ok"):
        items.append(_item("catalogue_satellite", "Catalogued satellite / debris (satmatch nearest miss)",
                           "excluded", f"no catalogued object within the {best.get('sat_class')} thresholds "
                                       f"(best NORAD {best.get('norad_id')}: d_x={best.get('d_x_arcsec')} arcsec vs "
                                       f"{best.get('dx_threshold_arcsec')}, d_a={best.get('d_a_arcsec')} arcsec vs "
                                       f"{best.get('da_threshold_arcsec')}, TLE age {best.get('tle_age_days')} d)."))
    else:
        items.append(_item("catalogue_satellite", "Catalogued satellite / debris (satmatch nearest miss)",
                           "not_checked", sat.get("error") or "satmatch nearest-miss not computed."))
    n_train = train.get("n_in_train") or 0
    if n_train and int(n_train) >= SAME_EXPOSURE_TRAIN_MIN:
        items.append(_item("same_exposure_glint_train", "Glint train in the same exposure (>=3 unexplained, great circle 5 arcsec)",
                           "pattern", f"{n_train} unexplained flashes in this exposure lie on one great circle "
                                      f"within 5 arcsec (tracklet {train.get('tracklet_id')}). The preregistered Tier-2 rule. "
                                      "Three points often line up by chance in a crowded exposure, so this alone is not "
                                      "evidence of a real train."))
    elif train.get("exposures_checked") is not None:
        items.append(_item("same_exposure_glint_train", "Glint train in the same exposure (>=3 unexplained, great circle 5 arcsec)",
                           "excluded", "this flash is in no >=3-point same-exposure great-circle group of unexplained flashes."))
    else:
        items.append(_item("same_exposure_glint_train", "Glint train in the same exposure (>=3 unexplained, great circle 5 arcsec)",
                           "not_checked", "flash-level table not available to run the exposure test."))
    gsrc = gaia.get("sources") or []
    g1 = [g for g in gsrc if g.get("within_1p5arcsec") or (g.get("sep_epoch_arcsec") or 1e9) <= GAIA_EXPLAIN_RADIUS_AS
          or (g.get("sep_catalogue_arcsec") or 1e9) <= GAIA_EXPLAIN_RADIUS_AS]
    g5 = [g for g in gsrc if g.get("within_5arcsec") or (g.get("sep_epoch_arcsec") or 1e9) <= GAIA_MATCH_RADIUS_AS]
    if g1:
        g = g1[0]
        items.append(_item("gaia_star", "Gaia DR3 star within 1.5 arcsec (propagated)",
                           "explains", f"source {g.get('source_id')}: propagated sep {g.get('sep_epoch_arcsec'):.1f} arcsec, "
                                       f"G={g.get('phot_g_mean_mag')}, parallax {g.get('parallax')}."))
    elif g5:
        g = g5[0]
        items.append(_item("gaia_star", "Gaia DR3 star within 1.5 arcsec (propagated)",
                           "inconclusive", f"nearest Gaia source {g.get('source_id')} at propagated "
                                          f"{g.get('sep_epoch_arcsec'):.1f} arcsec, G={g.get('phot_g_mean_mag')}: outside 1.5 arcsec "
                                          "but inside 5 arcsec; PSF wings / a faint companion cannot be excluded."))
    elif gaia.get("n_sources") is not None:
        items.append(_item("gaia_star", "Gaia DR3 star within 1.5 arcsec (propagated)",
                           "excluded", f"no Gaia DR3 source within 5 arcsec propagated (nearest "
                                       f"{gaia.get('nearest_sep_epoch_arcsec')} arcsec, {gaia.get('n_sources')} within "
                                       f"{GAIA_QUERY_RADIUS_AS:.0f} arcsec)."))
    else:
        items.append(_item("gaia_star", "Gaia DR3 star within 1.5 arcsec (propagated)",
                           "not_checked", gaia.get("error") or "Gaia query not run."))
    bright = [g for g in gsrc if (_num_or_none(g.get("phot_g_mean_mag")) is not None
                                  and _num_or_none(g.get("phot_g_mean_mag")) < 10)
              and min(g.get("sep_epoch_arcsec") or 1e9, g.get("sep_catalogue_arcsec") or 1e9) <= 90]
    if bright:
        g = bright[0]
        items.append(_item("bright_neighbour_artifact", "Bright-star ghost / halo (bright Gaia source nearby)",
                           "inconclusive", f"G={g.get('phot_g_mean_mag')} source {g.get('source_id')} at "
                                           f"{min(g.get('sep_epoch_arcsec') or 1e9, g.get('sep_catalogue_arcsec') or 1e9):.1f} arcsec: "
                                           "inside the usual ghost/halo zone; needs the cutout."))
    elif gaia.get("n_sources") is None:
        items.append(_item("bright_neighbour_artifact", "Bright-star ghost / halo (bright Gaia source nearby)",
                           "not_checked", gaia.get("error") or "Gaia query not run."))
    else:
        items.append(_item("bright_neighbour_artifact", "Bright-star ghost / halo (bright Gaia source nearby)",
                           "excluded", "no G<10 Gaia source within 90 arcsec."))
    img_q = ev.get("image_quality") or {}
    if img_q.get("infobits") is not None:
        items.append(_item("image_quality", "Bad image / subtraction (infobits, alerts per image)",
                           "explains" if img_q.get("infobits_bad") else "excluded",
                           f"infobits={img_q.get('infobits')}; {img_q.get('n_alerts_image')} alerts in this image "
                           f"(median over the night's images: {img_q.get('n_alerts_night_median')})."))
    else:
        items.append(_item("image_quality", "Bad image / subtraction (infobits, alerts per image)",
                           "not_checked", "IRSA image row unavailable."))
    elong, fratio = streak.get("elong"), streak.get("fwhm_ratio")
    b_min = _num_or_none(flash.get("b_min"))  # star-width rule, docs/shape_check.md
    if b_min is not None and not flash.get("starlike"):
        items.append(_item("cosmic_ray_or_artifact", "Cosmic ray / sharp artifact (star width, C3/C6 scores)", "likely",
                           f"sharper than a star image: bimage={alert.get('bimage')} px, below the {b_min:.2f} px that "
                           f"95% of known asteroids exceed at this seeing and brightness; probably a detector hit."))
    elif streak.get("is_streak_like"):
        items.append(_item("cosmic_ray_or_artifact", "Cosmic ray / sharp artifact (star width, C3/C6 scores)",
                           "inconclusive" if (alert.get("drb") or 0) >= 0.5 else "likely",
                           f"fwhm_ratio={fratio}, elong={elong} is outside the C5 point-like window "
                           f"(drb={alert.get('drb')}, rb={alert.get('rb')})."))
    else:
        items.append(_item("cosmic_ray_or_artifact", "Cosmic ray / sharp artifact (star width, C3/C6 scores)",
                           "excluded" if b_min is not None else "inconclusive",
                           f"point-like: bimage={alert.get('bimage')} px, fwhm_ratio={fratio}, elong={elong}; "
                                       f"drb={alert.get('drb')}, rb={alert.get('rb')}, nbad={alert.get('nbad')}."))
    edge_dist = _num_or_none(alert.get("mindtoedge"))
    items.append(_item("edge_or_defect", "Quadrant edge / defect",
                       "excluded" if (edge_dist is not None and edge_dist >= 20) else "inconclusive",
                       f"mindtoedge={edge_dist} px (C4 needs >= 20), nbad={alert.get('nbad')}."))
    sep_moon, illum = moon.get("sep_deg"), moon.get("illumination_frac")
    if sep_moon is None:
        items.append(_item("moon_scattered_light", "Moon scattered light", "not_checked",
                           moon.get("error") or "Moon position not computed."))
    else:
        close_moon = sep_moon < 15 and (illum or 0) > 0.5
        items.append(_item("moon_scattered_light", "Moon scattered light",
                           "inconclusive" if close_moon else "excluded",
                           f"Moon sep {sep_moon:.1f} deg, illumination {illum:.2f}."
                           + (" Close and bright: check the sky background on the cutout." if close_moon else "")))
    tns_other = [o for o in tns.get("objects") or [] if not _is_own_tns_report(o, s.get("jd"))]
    if tns.get("ok") and tns.get("objects") and not tns_other:
        items.append(_item("tns_match", "Known transient (TNS within 5 arcsec)",
                           "inconclusive", f"{', '.join(str(o.get('Name')) for o in tns['objects'])}: an unclassified "
                                           "TNS report of this same detection, which explains nothing."))
    elif tns.get("ok") and tns.get("objects"):
        items.append(_item("tns_match", "Known transient (TNS within 5 arcsec)",
                           "explains", f"{tns.get('n_objects', len(tns['objects']))} TNS entr(ies) within 5 arcsec "
                                       f"({tns.get('route')})."))
    elif tns.get("ok"):
        items.append(_item("tns_match", "Known transient (TNS within 5 arcsec)",
                           "excluded", f"no TNS entry within 5 arcsec ({tns.get('route')})."))
    else:
        items.append(_item("tns_match", "Known transient (TNS within 5 arcsec)",
                           "not_checked", tns.get("error") or "TNS search failed."))
    var = [g for g in gsrc if str(g.get("phot_variable_flag") or "").upper().startswith("V")
           and min(g.get("sep_epoch_arcsec") or 1e9, g.get("sep_catalogue_arcsec") or 1e9) <= 30]
    neigh_n = len(neigh) if neigh is not None else 0
    if var:
        items.append(_item("variable_star", "Variable star / flare (Gaia variable flag or repeats)",
                           "inconclusive", f"Gaia variable source(s) within 30 arcsec: {len(var)}; "
                                          f"{neigh_n} other kept alert(s) within 5 arcsec."))
    elif neigh_n:
        items.append(_item("variable_star", "Variable star / flare (Gaia variable flag or repeats)",
                           "inconclusive", f"{neigh_n} other kept ZTF alert(s) within 5 arcsec at other epochs: "
                                          "a repeating source (variable star / AGN) cannot be excluded."))
    else:
        items.append(_item("variable_star", "Variable star / flare (Gaia variable flag or repeats)",
                           "excluded", "no Gaia variable flag within 30 arcsec and no other kept alert within 5 arcsec."))
    n15 = len(neigh15) if neigh15 is not None else 0
    if n15 >= 1:
        items.append(_item("repeat_at_position", "Repeat detection at the same position (Tier-2 rule)",
                           "pattern", f"{n15} other kept alert(s) within 1.5 arcsec (different epochs): a repeating "
                                      "source. C2 survivors cannot have one, so this also flags a history anomaly."))
    else:
        items.append(_item("repeat_at_position", "Repeat detection at the same position (Tier-2 rule)",
                           "excluded", "no other kept alert within 1.5 arcsec (C2 isolation also holds)."))
    if not covr:
        items.append(_item("other_epoch_coverage_empty", "Seen once, position empty at other epochs",
                           "not_checked", "image coverage lookup failed."))
    elif covr.get("n_deeper_public_other") and not n15:
        items.append(_item("other_epoch_coverage_empty", "Seen once, position empty at other epochs",
                           "excluded", f"{covr['n_deeper_public_other']} other public image(s) at least as deep as "
                                       f"the flash cover the position within +/-{covr.get('window_days')} d, and no kept "
                                       "alert lies within 1.5 arcsec (kept tables hold ndethist<=2 plus a 1% sample)."))
    else:
        items.append(_item("other_epoch_coverage_empty", "Seen once, position empty at other epochs",
                           "inconclusive", f"{covr.get('n_images_covering')} covering image(s) within "
                                          f"+/-{covr.get('window_days')} d, {covr.get('n_deeper_public_other', 0)} other "
                                          f"deep public one(s); {n15} kept alert(s) within 1.5 arcsec."))
    persistent = [o for o in (lc.get("objects") or []) if o.get("n_epochs", 0) >= 2 and (o.get("min_sep_arcsec") or 1e9) <= 2.5]
    if persistent:
        items.append(_item("persistent_source_dr", "Persistent source at the position (IRSA DR history)",
                           "inconclusive", f"{len(persistent)} DR object(s) with >=2 epochs within 2.5 arcsec: a "
                                          "persistent/variable source is possible."))
    elif lc.get("ok"):
        items.append(_item("persistent_source_dr", "Persistent source at the position (IRSA DR history)",
                           "excluded", f"no DR object with >=2 epochs within 2.5 arcsec ({lc.get('n_objects')} objects, "
                                       f"{lc.get('n_epochs')} epochs within 5 arcsec)."))
    else:
        items.append(_item("persistent_source_dr", "Persistent source at the position (IRSA DR history)",
                           "not_checked", lc.get("error") or "IRSA light-curve history not fetched."))
    items.append(_item("streak_aircraft_meteor", "Aircraft / meteor streak",
                       "likely" if streak.get("is_streak_like") else "excluded",
                       f"elong={elong}, fwhm_ratio={fratio}; a streak would elongate the profile."))
    items.append(_item("visual_cutout_inspection", "Human visual inspection of the cutouts",
                       "not_checked", "needs a person: shape, neighbours, trail or halo in "
                                      "cutout_science/template/difference.png."))
    dpsf, sg = _num_or_none(alert.get("distpsnr1")), _num_or_none(alert.get("sgscore1"))
    if dpsf is None or not (0 <= dpsf <= 30):
        ps1 = "packet lists no PS1 source within 30 arcsec"
    else:
        ps1 = f"nearest PS1 source (packet) at {dpsf:.2f} arcsec, sgscore1={sg}"
    near_ps1 = dpsf is not None and 0 <= dpsf <= 5
    items.append(_item("deep_survey_counterpart", "PS1 / Gaia counterpart within 5 arcsec",
                       "inconclusive" if (near_ps1 or g5) else
                       ("excluded" if gaia.get("n_sources") is not None and dpsf is not None else "not_checked"),
                       f"{ps1}; Gaia within 5 arcsec: {len(g5) if gaia.get('n_sources') is not None else 'not queried'}. "
                       "The deep images themselves are not inspected automatically (see the links)."))
    return items


def propose_tier(ev: dict) -> dict:
    """Evidence tier (plan section 7) proposed automatically from the checklist.

    Tier 0 (explained) needs an `explains`/`likely` item; Tier 2 needs a
    `pattern` item (Tier-2 train rule, repeat at the position) or a mover
    tracklet; otherwise Tier 1. Tier 3 is never proposed here (independent
    confirmation). An explicit override in ev['tier_override'] wins.
    """
    items = ev.get("checklist") or []
    expl = [i for i in items if i["status"] in HARD_STATUSES]
    like = [i for i in items if i["status"] in LIKELY_STATUSES]
    pat = [i for i in items if i["status"] in PATTERN_STATUSES]
    mov = ev.get("mover") or {}
    if expl:
        tier, reasons = 0, [f"explained by {i['key']}: {i['evidence']}" for i in expl]
    elif like:
        tier, reasons = 0, [f"probably explained by {i['key']}: {i['evidence']}" for i in like]
    elif pat or str(mov.get("label") or "") == "tracklet":
        tier = 2
        reasons = [f"pattern: {i['key']}: {i['evidence']}" for i in pat]
        if str(mov.get("label") or "") == "tracklet":
            reasons.append("mover tracklet (>=3 epochs, likely an uncatalogued asteroid; low priority)")
    else:
        tier, reasons = 1, ["no checklist item explains the flash; single unexplained event"]
    override = ev.get("tier_override")
    if override:
        tier = int(override.get("tier", tier))
        reasons = reasons + [str(override.get("reason") or "manual tier override")]
    open_items = [i for i in items if i["status"] in ("inconclusive", "not_checked")]
    tier_label = {0: "explained", 1: "single unexplained event",
                  2: "repeats / pattern", 3: "independently confirmed"}.get(int(tier), "custom")
    return {"tier": int(tier), "tier_label": tier_label,
            "reasons": reasons,
            "open_items": [{"key": i["key"], "status": i["status"], "evidence": i["evidence"]} for i in open_items],
            "explains_keys": [i["key"] for i in expl], "likely_keys": [i["key"] for i in like],
            "pattern_keys": [i["key"] for i in pat]}


# ---------------------------------------------------------------------------
# Orchestration: select the Q3 set, build and write dossiers
# ---------------------------------------------------------------------------

def _git_revision(root: Path) -> str | None:
    try:
        import subprocess

        completed = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(root), capture_output=True,
                                   text=True, timeout=20)
        return (completed.stdout.strip() or None) if completed.returncode == 0 else None
    except Exception:
        return None


def build_evidence(root: Path, cand: dict, client: HttpClient, neighbours5: pd.DataFrame,
                   neighbours15: pd.DataFrame, coverage: dict, same_train: dict,
                   out_dir: Path, tier_override=None, tle_dir=None) -> dict:
    """Run every check for one candidate and assemble the evidence dict."""
    root = Path(root)
    s = candidate_summary(cand)
    ev: dict = {"schema": "palomar-now/dossier-1", "summary": s, "candidate": cand,
                "blind_status": "tuning" if blind.is_tuning(str(cand["night"])) else "main",
                "tier_override": tier_override,
                "links": survey_links(cand)}
    ev["shadow"] = shadow_depth(cand)
    try:
        ev["moon"] = moon_info(cand)
    except Exception as exc:
        ev["moon"] = {"ok": False, "error": str(exc)}
    ev["streak"] = streak_info(cand)
    ev["mover"] = mover_result(root, cand)
    n_train, train_id = (same_train.get("labels") or {}).get(int(cand["candid"]), (0, -1))
    ev["same_exposure_train"] = {"n_in_train": int(n_train), "tracklet_id": int(train_id),
                                 "min_points": SAME_EXPOSURE_TRAIN_MIN,
                                 "exposures_checked": same_train.get("n_exposures_checked"),
                                 "skipped_exposures": same_train.get("skipped_exposures", [])[:10]}
    try:
        ev["satellite"] = satellite_nearest_miss(root, cand, tle_dir=tle_dir)
    except Exception as exc:
        ev["satellite"] = {"service": "satmatch", "ok": False, "error": str(exc)}
    gaia = None
    for attempt in range(2):
        try:
            gaia = gaia_cone(client, cand)
            break
        except Exception as exc:
            if attempt == 0:
                time.sleep(5.0)
                continue
            gaia = {"service": "gaia_dr3", "ok": False, "error": str(exc), "n_sources": None, "sources": []}
    ev["gaia"] = gaia
    ev["skybot"] = skybot_cone(client, cand)
    ev["mpchecker"] = mpchecker(client, cand)
    ev["neocp"] = neocp_list(client, cand)
    ev["tns"] = tns_search(client, cand)
    ev["lightcurve"] = irsa_lightcurve(client, cand)
    cut = fetch_cutouts(client, cand, out_dir)
    ev["cutouts"] = cut
    try:
        ev["legacy"] = fetch_legacy_cutout(client, cand, out_dir)
    except Exception as exc:
        ev["legacy"] = {"file": None, "error": str(exc)}
    nb5 = neighbours5[neighbours5["target_candid"] == int(cand["candid"])] if neighbours5 is not None and len(neighbours5) else pd.DataFrame()
    nb15 = neighbours15[neighbours15["target_candid"] == int(cand["candid"])] if neighbours15 is not None and len(neighbours15) else pd.DataFrame()
    ev["neighbours_5arcsec"] = nb5
    ev["neighbours_1p5arcsec"] = nb15
    ev["n_neighbours_5arcsec"] = int(len(nb5))
    ev["n_neighbours_1p5arcsec"] = int(len(nb15))
    cov_rows = coverage.get("rows") if coverage else pd.DataFrame()
    ev["coverage"] = {k: v for k, v in (coverage or {}).items() if k != "rows"}
    ev["coverage"]["rows"] = cov_rows
    alert = cand["alert"]
    img = cand.get("image") or {}
    ev["image_quality"] = image_quality(root, cand)
    ev["forced_photometry"] = {
        "ncovhist": alert.get("ncovhist"), "n_prv_det": alert.get("n_prv_det"),
        "n_prv_ul": alert.get("n_prv_ul"), "n_fp_hists": alert.get("n_fp_hists"),
        "jdstarthist": alert.get("jdstarthist"), "jdendhist": alert.get("jdendhist"),
        "note": "packet history counts; per-visit forced magnitudes need an IRSA account "
                "(the DR detection history is in lightcurve)."}
    ev["checklist"] = build_checklist(ev)
    ev["tier"] = propose_tier(ev)
    return ev


def render_markdown(ev: dict, runtime_s: float | None = None) -> str:
    s = ev.get("summary", {})
    cand = ev.get("candidate", {})
    alert = cand.get("alert", {})
    tier = ev.get("tier", {})
    L = []
    L.append(f"# Dossier: candid {s.get('candid')} ({ev.get('blind_status')})")
    L.append("")
    L.append(f"- **Proposed tier: {tier.get('tier')}** -- {tier.get('tier_label')}")
    for r in tier.get("reasons", []):
        L.append(f"  - {r}")
    L.append(f"- Object: `{s.get('objectId')}`  band {s.get('band')} (fid {s.get('fid')}), "
             f"magpsf {s.get('magpsf')}, pid {s.get('pid')}")
    L.append(f"- Position RA {s.get('ra')} Dec {s.get('dec')}  "
             f"({jd_to_iso(s.get('jd_mid'))} mid-exposure, JD {s.get('jd_mid')})")
    L.append(f"- Night: {s.get('night')} (blind: {ev.get('blind_status')}); "
             f"group (flash table): {(cand.get('flash') or {}).get('group')}")
    L.append("")
    L.append("## Ways to explain it away")
    L.append("")
    L.append("| Check | Status | Evidence |")
    L.append("|---|---|---|")
    for it in ev.get("checklist", []):
        L.append(f"| {it['label']} | **{it['status']}** | {it['evidence']} |")
    L.append("")
    sh = ev.get("shadow", {})
    L.append("## Shadow depth (`shadow_indep`, topocentric, mid-exposure)")
    L.append("")
    L.append(f"Geocentric angle at 42,164 km: {sh.get('geocentric_angle_42164_deg')} deg; "
             f"umbra edge {sh.get('umbra_edge_42164_deg')} deg; "
             f"**DFS margin {sh.get('dfs_margin_deg')} deg** (DFS >= 2); "
             f"in DFS: {sh.get('in_dfs_42164')}.")
    L.append("")
    L.append("| Orbit radius (km) | State | Geocentric angle (deg) | Umbra depth (km) |")
    L.append("|---:|---|---:|---:|")
    for k, v in sorted((sh.get("radii") or {}).items(), key=lambda kv: -float(kv[0])):
        L.append(f"| {k} | {v.get('state')} | {v.get('ang_geocentric_deg')} | {v.get('depth_umbra_km')} |")
    mo = ev.get("moon", {})
    L.append("")
    L.append(f"Moon: separation {mo.get('sep_deg')} deg, illumination {mo.get('illumination_frac')}, "
             f"altitude {mo.get('altitude_deg')} deg.")
    L.append("")
    cut = ev.get("cutouts", {})
    L.append("## Cutouts")
    L.append("")
    for kind in CUTOUT_KINDS:
        c = (cut.get("cutouts") or {}).get(kind, {})
        L.append(f"- {kind}: {c.get('file') or 'none'} (source: {c.get('source') or '-'})")
    if cut.get("montage"):
        L.append("")
        L.append(f"![montage]({cut['montage']})")
    leg = ev.get("legacy", {})
    if leg.get("file"):
        L.append(f"- Legacy Survey deep image: [{leg['file']}]({leg['file']})")
    L.append("")
    L.append("## Alert packet")
    L.append("")
    for k in ("jd", "magpsf", "sigmapsf", "fwhm", "elong", "nbad", "mindtoedge", "rb", "drb",
              "ndethist", "ncovhist", "n_prv_det", "n_prv_ul", "n_fp_hists", "ssdistnr", "ssnamenr",
              "distpsnr1", "sgscore1", "neargaia", "maggaia", "scorr", "classtar"):
        if k in alert:
            L.append(f"- {k}: {alert[k]}")
    fp = ev.get("forced_photometry", {})
    L.append(f"- forced-photometry/coverage history: ncovhist={fp.get('ncovhist')}, "
             f"n_prv_det={fp.get('n_prv_det')}, n_prv_ul={fp.get('n_prv_ul')}, "
             f"jd history {fp.get('jdstarthist')} .. {fp.get('jdendhist')}")
    lc = ev.get("lightcurve", {})
    L.append(f"- IRSA DR history within 5 arcsec: {lc.get('n_epochs')} epochs, "
             f"{lc.get('n_objects')} objects (see dossier.json).")
    L.append("")
    covr = (ev.get("coverage") or {})
    L.append("## Coverage near in time")
    L.append("")
    L.append(f"IRSA images covering the position within +/-{covr.get('window_days')} d: "
             f"{covr.get('n_images_covering')} (of which {covr.get('n_in_public_pids')} in the public "
             f"pid lists, {covr.get('n_deeper_not_in_public_pids')} deeper and absent). "
             "Rows: `coverage_neighbours.csv`.")
    L.append("")
    L.append("## Neighbouring ZTF alerts (kept tables, 5 arcsec slab)")
    L.append("")
    L.append(f"{ev.get('n_neighbours_5arcsec')} alert(s) within 5 arcsec, "
             f"{ev.get('n_neighbours_1p5arcsec')} within 1.5 arcsec: `neighbours_5arcsec.csv`, "
             "`neighbours_1p5arcsec.csv`.")
    L.append("")
    L.append("## Solar system, satellite, transient checks")
    L.append("")
    for name, key in (("SkyBoT", "skybot"), ("MPChecker", "mpchecker"), ("NEOCP", "neocp"),
                      ("TNS", "tns")):
        r = ev.get(key, {})
        L.append(f"- {name}: ok={r.get('ok')}, nearest sep {r.get('nearest_sep_arcsec')} arcsec, "
                 f"n={r.get('n_objects') if r.get('n_objects') is not None else len(r.get('objects', []))}"
                 + (f", error: {r.get('error')}" if r.get("error") else ""))
    sat = ev.get("satellite", {})
    best = sat.get("best_overall") or {}
    L.append(f"- Satellite nearest miss: NORAD {best.get('norad_id')} ({best.get('name') or '?'}, "
             f"{best.get('sat_class')}), d_x {best.get('d_x_arcsec')} arcsec, d_a {best.get('d_a_arcsec')} "
             f"arcsec, TLE age {best.get('tle_age_days')} d; matches thresholds: {sat.get('matches')}.")
    mv = ev.get("mover", {})
    L.append(f"- Mover: label '{mv.get('label')}' ({mv.get('source')}), rate {mv.get('rate_deg_day')} deg/day, "
             f"partners {mv.get('partner_candids')}.")
    g = ev.get("gaia", {})
    L.append(f"- Gaia DR3: {g.get('n_sources')} source(s) within {g.get('query_radius_arcsec')} arcsec "
             f"(nearest propagated {g.get('nearest_sep_epoch_arcsec')} arcsec).")
    L.append("")
    L.append("## Deep surveys")
    L.append("")
    links = ev.get("links", {})
    L.append(f"- Legacy Survey cutout: {links.get('legacy_cutout_url')}")
    L.append(f"- Legacy viewer: {links.get('legacy_viewer_url')}")
    L.append(f"- Pan-STARRS: {links.get('ps1_page_url')}")
    st = ev.get("streak", {})
    L.append(f"- Shape: elong {st.get('elong')}, fwhm_ratio {st.get('fwhm_ratio')} "
             f"(streak-like: {st.get('is_streak_like')}).")
    L.append("")
    L.append("## Provenance")
    L.append("")
    L.append(f"- runtime: {round(runtime_s, 1) if runtime_s is not None else None} s (this candidate; "
             "excludes the batch neighbour scan and Gaia prefetch)")
    L.append(f"- git revision: {ev.get('git_revision')}  (code version at dossier build)")
    L.append("- Tier definitions: plan section 7. Tier 3 requires independent confirmation and is never automatic.")
    # Readable numbers: at most 4 decimals, except Julian dates and coordinates in links.
    return re.sub(r"(?<![\w.=])-?\d{1,6}\.\d{5,}\b", lambda m: f"{float(m.group()):.4f}", "\n".join(L) + "\n")


def _json_evidence(ev: dict, runtime_s: float) -> dict:
    out = dict(ev)
    out["runtime_s"] = round(float(runtime_s), 3)
    return jsonable(out)


def write_dossier(ev: dict, out_dir: Path, runtime_s: float) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    nb = ev.get("neighbours_5arcsec")
    nb15 = ev.get("neighbours_1p5arcsec")
    if isinstance(nb, pd.DataFrame):
        nb.to_csv(out_dir / "neighbours_5arcsec.csv", index=False)
    if isinstance(nb15, pd.DataFrame):
        nb15.to_csv(out_dir / "neighbours_1p5arcsec.csv", index=False)
    cov_rows = (ev.get("coverage") or {}).get("rows")
    if isinstance(cov_rows, pd.DataFrame):
        cov_rows.to_csv(out_dir / "coverage_neighbours.csv", index=False)
    (out_dir / "dossier.json").write_text(json.dumps(_json_evidence(ev, runtime_s), indent=1, default=str))
    (out_dir / "dossier.md").write_text(render_markdown(ev, runtime_s))
    return out_dir / "dossier.md"


def select_q3(results_dir, flashes_path=None, open_main: bool = False, region: str = "dfs_42164") -> pd.DataFrame:
    """Amendment-2-G selection: every unexplained flash (all bands) inside the
    DFS at 42,164 km, ranked (Tier-2 patterns first, mover tracklets last,
    deeper-in-DFS first). Reads the flash-level table written by
    ``run_shadow_test.py --write-flashes``. Blind rule: main-sample nights
    refuse unless ``open_main``."""
    results_dir = Path(results_dir)
    if flashes_path is None:
        candidates = sorted(results_dir.glob("*_flashes.parquet"), key=lambda p: p.stat().st_mtime)
        if not candidates:
            raise FileNotFoundError(f"no *_flashes.parquet under {results_dir}; run run_shadow_test.py --write-flashes first")
        flashes_path = candidates[-1]
    flashes = pd.read_parquet(flashes_path)
    if "group" not in flashes.columns or f"in_{region}" not in flashes.columns:
        raise ValueError(f"{flashes_path} lacks group/in_{region} columns (need --write-flashes output)")
    flashes = flashes.copy()
    flashes["night"] = flashes["night"].astype(str)
    if not open_main:
        bad = [n for n in flashes["night"].unique() if not blind.is_tuning(str(n))]
        if bad:
            raise SystemExit(f"{len(bad)} main-sample nights in {flashes_path} (first {bad[0]}); "
                             "refusing before the freeze run (pass --open-main only after it)")
    sel = flashes[(flashes["group"] == "unexplained") & flashes[f"in_{region}"].astype(bool)].copy()
    trains = same_exposure_trains(flashes, sel["candid"].tolist())
    labels = trains["labels"]
    sel["train_n"] = [int(labels.get(int(c), (0, -1))[0]) for c in sel["candid"]]
    sel["tier2_train"] = sel["train_n"] >= SAME_EXPOSURE_TRAIN_MIN
    if "mover_label" not in sel.columns:  # the runner does not compute them
        if "pid" not in sel.columns:
            sel["pid"] = np.nan
        labels_by_candid: dict = {}
        for night, group in sel.groupby("night"):
            lab = night_movers(results_dir.parent, night, group)
            if lab is not None:
                labels_by_candid.update(zip(lab["candid"], lab["mover_label"]))
        sel["mover_label"] = sel["candid"].map(labels_by_candid)
    sel["mover_label"] = sel["mover_label"].fillna("")
    sel["is_mover_tracklet"] = sel["mover_label"].astype(str) == "tracklet"
    if "dfs_margin_deg" not in sel.columns:
        sel["dfs_margin_deg"] = np.nan
    sel["priority"] = np.where(sel["tier2_train"], 0, np.where(sel["is_mover_tracklet"], 2, 1))
    sel = sel.sort_values(["priority", "dfs_margin_deg", "candid"],
                          ascending=[True, False, True]).reset_index(drop=True)
    sel.insert(0, "rank", np.arange(1, len(sel) + 1))
    sel.attrs["skipped_exposures"] = trains["skipped_exposures"]
    sel.attrs["flashes_path"] = str(flashes_path)
    return sel


def build_dossiers(root: Path, candids_nights, out_root: Path, cache_dir: Path,
                   flashes_path=None, open_main: bool = False, tle_dir=None,
                   tier_overrides: dict | None = None) -> list[dict]:
    """Build dossiers for (candid, night) pairs. Returns per-candidate records."""
    root, out_root = Path(root), Path(out_root)
    client = HttpClient(cache=DiskCache(cache_dir))
    cands = [load_candidate(root, str(night), int(candid), flashes_path=flashes_path)
             for candid, night in candids_nights]
    targets = pd.DataFrame([{"candid": c["candid"], "ra": c["alert"]["ra"], "dec": c["alert"]["dec"]}
                            for c in cands])
    nights = allowed_nights(root, open_main)
    t0 = time.time()
    nb5 = scan_neighbours(root, targets, nights, NEIGHBOUR_RADIUS_AS)
    nb15 = scan_neighbours(root, targets, nights, NEIGHBOUR_RADIUS_MIN_AS)
    print(f"neighbour scan over {len(nights)} nights: {time.time()-t0:.1f}s "
          f"({len(nb5)} rows at 5 arcsec)", flush=True)
    flashes = pd.read_parquet(flashes_path) if flashes_path else None
    if flashes is not None and "night" in flashes.columns:
        flashes["night"] = flashes["night"].astype(str)
    trains = same_exposure_trains(flashes, [c["candid"] for c in cands])
    records = []
    prefetch_gaia(client, cands)
    for cand in cands:
        tc = time.time()
        out_dir = out_root / str(cand["candid"])
        covr = image_coverage(root, cand)
        ev = build_evidence(root, cand, client, nb5, nb15, covr, trains, out_dir,
                            tier_override=(tier_overrides or {}).get(int(cand["candid"])), tle_dir=tle_dir)
        ev["git_revision"] = _git_revision(root)
        runtime = time.time() - tc
        write_dossier(ev, out_dir, runtime)
        s = ev["summary"]
        rec = {"candid": int(cand["candid"]), "night": str(cand["night"]), "band": s.get("band"),
               "magpsf": s.get("magpsf"), "dfs_margin_deg": (ev.get("shadow") or {}).get("dfs_margin_deg"),
               "tier": (ev.get("tier") or {}).get("tier"), "out_dir": str(out_dir),
               "runtime_s": round(runtime, 2),
               "n_neighbours_5arcsec": ev.get("n_neighbours_5arcsec")}
        records.append(rec)
        print(f"candid {cand['candid']}: tier {rec['tier']}, {runtime:.1f}s -> {out_dir}", flush=True)
    return records


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd")
    ps = sub.add_parser("select", help="list the ranked Q3 candidates (Amendment 2 G)")
    ps.add_argument("--results-dir", default="results")
    ps.add_argument("--flashes", default=None, help="flash-level parquet (default: newest *_flashes.parquet)")
    ps.add_argument("--open-main", action="store_true")
    ps.add_argument("--show", type=int, default=30)
    pb = sub.add_parser("build", help="build dossiers for the top-N Q3 candidates")
    pb.add_argument("--root", default=".")
    pb.add_argument("--results-dir", default="results")
    pb.add_argument("--flashes", default=None)
    pb.add_argument("--out-dir", default=None, help="default <results-dir>/candidates")
    pb.add_argument("--cache-dir", default=None, help="default <root>/data/dossier_cache")
    pb.add_argument("--top", type=int, default=5)
    pb.add_argument("--candid", action="append", default=[])
    pb.add_argument("--night", action="append", default=[])
    pb.add_argument("--open-main", action="store_true")
    pb.add_argument("--tle-dir", default=None)
    args = ap.parse_args(argv)
    root = Path(getattr(args, "root", ".") or ".")
    if args.cmd == "select":
        sel = select_q3(args.results_dir, args.flashes, open_main=args.open_main)
        shown = sel.head(args.show)
        print(shown[["rank", "candid", "night", "band", "magpsf", "dfs_margin_deg",
                     "tier2_train", "is_mover_tracklet"]].to_string(index=False)
              if len(shown) else "(no unexplained flashes inside the DFS)")
        return 0
    if args.cmd == "build":
        results_dir = Path(args.results_dir)
        out_root = Path(args.out_dir) if args.out_dir else results_dir / "candidates"
        cache_dir = Path(args.cache_dir) if args.cache_dir else root / "data" / "dossier_cache"
        if args.candid:
            pairs = [(int(c), args.night[i] if i < len(args.night) else None)
                     for i, c in enumerate(args.candid)]
            if any(n is None for _, n in pairs):
                raise SystemExit("--candid requires a matching --night for each candid")
            allowed_nights(root, args.open_main, [n for _, n in pairs])
        else:
            sel = select_q3(args.results_dir, args.flashes, open_main=args.open_main)
            pairs = list(zip(sel["candid"].tolist(), sel["night"].tolist()))[:args.top]
            ranking = sel[["rank", "candid", "night", "band", "fid", "magpsf", "dfs_margin_deg",
                           "tier2_train", "is_mover_tracklet", "priority"]]
            ranking = ranking[[c for c in ranking.columns if c in sel.columns]]
            out_root.mkdir(parents=True, exist_ok=True)
            ranking.to_csv(out_root / "q3_ranking.csv", index=False)
            print(f"Q3 ranking: {len(sel)} unexplained DFS flashes -> {out_root / 'q3_ranking.csv'}", flush=True)
        flashes_path = args.flashes or (None if args.candid else sel.attrs["flashes_path"])
        recs = build_dossiers(root, pairs, out_root, cache_dir, flashes_path=flashes_path,
                              open_main=args.open_main, tle_dir=args.tle_dir)
        print(json.dumps(recs, indent=1, default=str))
        return 0
    ap.print_help()
    return 2


if __name__ == "__main__":
    raise SystemExit(main())