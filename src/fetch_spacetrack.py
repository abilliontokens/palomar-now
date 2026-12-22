"""Download historical TLEs and the full SATCAT from Space-Track.

Years up to 2020 come from Space-Track's yearly zip bundles (their recommended route for large
ranges; fetched once by browser into data/tle/zips/). Space-Track publishes no bundles after
2020, so 2021 onward is pulled here from `gp_history`, one 7-day EPOCH window per request, each
window downloaded exactly once (gzip text in data/tle/gp_history/<start>.tle.gz; the file's
existence marks it done).

Rate limits: Space-Track allows < 30 requests/min and < 300/hour; this script makes at most one
request every 20 s (180/hour).

Usage (server):
    .venv/bin/python src/fetch_spacetrack.py --start 2021-01-01
    .venv/bin/python src/fetch_spacetrack.py --satcat
"""
from __future__ import annotations

import argparse
import gzip
import logging
import os
import time
from datetime import date, timedelta

import requests
from dotenv import load_dotenv

import diskguard

BASE = "https://www.space-track.org"
UA = "palomar-now research (github.com/abilliontokens/palomar-now)"
OUT = diskguard.ROOT / "data" / "tle"
MIN_INTERVAL_S = 20
WINDOW_DAYS = 7

log = logging.getLogger("spacetrack")
ROW_CAP = 500_000  # Space-Track's per-response row limit, observed on 41 windows in 2025-26


class Session:
    def __init__(self):
        load_dotenv(diskguard.ROOT / ".env")
        self.s = requests.Session()
        self.s.headers["User-Agent"] = UA
        self.last = 0.0
        self.login()

    def login(self) -> None:
        r = self.s.post(f"{BASE}/ajaxauth/login", timeout=60,
                        data={"identity": os.environ["SPACETRACK_USER"], "password": os.environ["SPACETRACK_PASS"]})
        r.raise_for_status()
        if "Failed" in r.text:
            raise RuntimeError("Space-Track login failed")

    def get(self, path: str) -> bytes:
        for attempt in range(5):
            wait = self.last + MIN_INTERVAL_S - time.time()
            if wait > 0:
                time.sleep(wait)
            self.last = time.time()
            try:
                r = self.s.get(f"{BASE}{path}", timeout=600)
                if r.status_code == 401:
                    self.login()
                    continue
                r.raise_for_status()
                return r.content
            except requests.RequestException as e:
                log.warning("%s attempt %d: %r", path, attempt + 1, e)
                time.sleep(120 * 2**attempt)
        raise RuntimeError(f"{path}: failed 5 times")


def _query_range(st: Session, d: date, e: date) -> bytes:
    """TLE text for EPOCH d..e. Space-Track silently caps a response at ROW_CAP element sets,
    so a capped answer is split in half (by days) and re-queried until no part is capped."""
    body = st.get(f"/basicspacedata/query/class/gp_history/EPOCH/{d.isoformat()}--{e.isoformat()}"
                  f"/orderby/NORAD_CAT_ID,EPOCH/format/tle")
    if body.count(b"\n") // 2 < ROW_CAP:
        return body
    if (e - d).days <= 1:
        raise RuntimeError(f"{d}..{e}: one day still hits the {ROW_CAP} row cap")
    mid = d + timedelta(days=(e - d).days // 2)
    log.info("%s..%s capped at %d sets; splitting at %s", d, e, ROW_CAP, mid)
    # Ranges are inclusive, so element sets at exactly `mid` appear twice; the TLE store dedupes.
    return _query_range(st, d, mid) + _query_range(st, mid, e)


def _is_capped(path) -> bool:
    # The gzip trailer holds the uncompressed size; a full 500,000-set response is ~71 MB, so
    # only files near that size need the exact line count.
    with open(path, "rb") as f:
        f.seek(-4, os.SEEK_END)
        if int.from_bytes(f.read(4), "little") < 60_000_000:
            return False
    with gzip.open(path, "rb") as f:
        return sum(1 for _ in f) // 2 >= ROW_CAP


def fetch_history(st: Session, start: date, end: date) -> None:
    out = OUT / "gp_history"
    out.mkdir(parents=True, exist_ok=True)
    d = start
    while d + timedelta(days=WINDOW_DAYS) <= end:  # only whole windows, so every file is final
        e = d + timedelta(days=WINDOW_DAYS)
        path = out / f"{d.isoformat()}.tle.gz"
        if path.exists() and _is_capped(path):
            log.info("%s was written from a capped response; refetching", path.name)
            path.unlink()
        if not path.exists():
            diskguard.ensure_room(300 * 1024**2)
            t = time.time()
            body = _query_range(st, d, e)
            tmp = path.with_suffix(".tmp")
            with gzip.open(tmp, "wb", compresslevel=6) as f:
                f.write(body)
            os.replace(tmp, path)
            log.info("%s..%s %d sets %.1f MB %.0fs", d, e, body.count(b"\n") // 2, len(body) / 1e6, time.time() - t)
        d = e


def fetch_satcat(st: Session) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    body = st.get("/basicspacedata/query/class/satcat/orderby/NORAD_CAT_ID/format/json")
    path = OUT / f"satcat_{date.today().isoformat()}.json.gz"
    with gzip.open(path, "wb") as f:
        f.write(body)
    log.info("satcat %.1f MB -> %s", len(body) / 1e6, path.name)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="2021-01-01")
    ap.add_argument("--end", default=(date.today() - timedelta(days=1)).isoformat())
    ap.add_argument("--satcat", action="store_true", help="download the full SATCAT (incl. decayed) instead")
    args = ap.parse_args()
    (diskguard.ROOT / "logs").mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.FileHandler(diskguard.ROOT / "logs" / "fetch_spacetrack.log"),
                                  logging.StreamHandler()])
    st = Session()
    if args.satcat:
        fetch_satcat(st)
    else:
        fetch_history(st, date.fromisoformat(args.start), date.fromisoformat(args.end))


if __name__ == "__main__":
    main()
