"""Download ZTF science-image metadata (one row per CCD quadrant image) from IRSA TAP.

This is the geometry side of the denominator: quadrant corners, time, filter, depth and seeing.
Which images belong to the public alert stream comes from the alert-derived pids table
(`stream_uw_alerts.py`); the two are joined on `pid` in Phase 6.

Pulled in half-month chunks of obsjd into data/irsa_meta/<YYYY-MM-a|b>.parquet. A chunk file's
existence marks it done, so the job resumes after an interruption.

Usage (server):
    nice -n 15 .venv/bin/python src/fetch_irsa_meta.py --start 2018-03 --end 2026-12
"""
from __future__ import annotations

import argparse
import io
import logging
import os
import time

import pandas as pd
import requests
from astropy.time import Time

import diskguard

TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
UA = "palomar-now research (github.com/abilliontokens/palomar-now)"
OUT = diskguard.ROOT / "data" / "irsa_meta"
COLUMNS = ("pid, expid, nid, obsjd, exptime, field, ccdid, qid, rcid, fid, seeing, airmass, "
           "moonillf, moonesb, maglimit, infobits, ra, dec, ra1, dec1, ra2, dec2, ra3, dec3, ra4, dec4")
MAXREC = 3_000_000

log = logging.getLogger("irsa")


def chunks(start: str, end: str):
    for month in pd.period_range(start, end, freq="M"):
        mid = month.start_time + pd.Timedelta(days=15)
        yield f"{month}-a", month.start_time, mid
        yield f"{month}-b", mid, (month + 1).start_time


def fetch(name: str, t0: pd.Timestamp, t1: pd.Timestamp) -> int:
    path = OUT / f"{name}.parquet"
    if path.exists():
        return -1
    diskguard.ensure_room(200 * 1024**2)
    jd0, jd1 = Time(t0.to_pydatetime(), scale="utc").jd, Time(t1.to_pydatetime(), scale="utc").jd
    query = f"SELECT {COLUMNS} FROM ztf.ztf_current_meta_sci WHERE obsjd >= {jd0} AND obsjd < {jd1}"
    for attempt in range(5):
        try:
            r = requests.get(TAP, params={"QUERY": query, "FORMAT": "csv", "MAXREC": MAXREC},
                             headers={"User-Agent": UA}, timeout=1800)
            r.raise_for_status()
            df = pd.read_csv(io.BytesIO(r.content))
            break
        except Exception as e:
            log.warning("%s attempt %d: %r", name, attempt + 1, e)
            time.sleep(60 * 2**attempt)
    else:
        raise RuntimeError(f"{name}: TAP failed 5 times")
    if len(df) >= MAXREC:
        raise RuntimeError(f"{name}: hit MAXREC, split the chunk")
    tmp = path.with_suffix(".tmp")
    df.to_parquet(tmp, compression="zstd", index=False)
    os.replace(tmp, path)
    return len(df)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", default="2018-03")
    ap.add_argument("--end", default=pd.Timestamp.utcnow().strftime("%Y-%m"))
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    (diskguard.ROOT / "logs").mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.FileHandler(diskguard.ROOT / "logs" / "fetch_irsa_meta.log"),
                                  logging.StreamHandler()])
    for name, t0, t1 in chunks(args.start, args.end):
        if t1 > pd.Timestamp.utcnow().tz_localize(None) - pd.Timedelta(days=2):
            log.info("%s not finished yet (ends %s), skipped", name, t1.date())
            continue
        t = time.time()
        n = fetch(name, t0, t1)
        if n >= 0:
            log.info("%s rows=%d %.0fs", name, n, time.time() - t)


if __name__ == "__main__":
    main()
