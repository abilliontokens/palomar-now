"""Stream ZTF public alert tarballs from UW, filter in memory, keep derived tables only.

Raw tarballs are never written to disk: `curl | gzip -dc` feeds a tar stream and every alert is
parsed on the fly. Per night, under data/alerts/<YYYYMMDD>/:

- oneoff.parquet  all candidate fields for positive alerts with ndethist <= 2 (loose pre-filter;
                  the frozen cuts of preregistration.md are applied later, in Phase 4)
- sample.parquet  the same fields for a 1% hash-selected sample of every alert (crc32(candid)
                  % 100 == 0): a control sample of the whole public stream
- pids.parquet    one row per quadrant image (pid) that produced any public alert: the
                  denominator's list of images that were actually processed into the stream
- done.json       counts and timings; its presence marks the night finished (resume key)

Image cutouts are not kept (about 28 KB per alert, ~4 TB for all one-offs); survivors of the
Phase 4 cuts get cutouts from Fink or the IRSA image service.

Usage (server):
    src/jobs.sh start alerts      # tmux + memory-capped systemd scope, 4 workers
    .venv/bin/python src/stream_uw_alerts.py --nights 20240115 --limit-alerts 50000   # pilot
"""
from __future__ import annotations

import argparse
import io
import json
import logging
import multiprocessing as mp
import os
import re
import subprocess
import tarfile
import time
import zlib
from pathlib import Path

import fastavro
import pyarrow as pa
import pyarrow.parquet as pq
import requests

import blind
import diskguard

BASE_URL = "https://ztf.uw.edu/alerts/public/"
UA = "palomar-now research (github.com/abilliontokens/palomar-now)"
OUT = diskguard.ROOT / "data" / "alerts"
LOG_DIR = diskguard.ROOT / "logs"
NIGHT_RE = re.compile(r'href="ztf_public_(\d{8})\.tar\.gz"')
# Expected kept bytes per night, checked against the disk guard before each night starts.
EXPECTED_NIGHT_BYTES = 100 * 1024**2
SYNC_LEN = 16

log = logging.getLogger("uw")


def list_nights() -> list[str]:
    r = requests.get(BASE_URL, headers={"User-Agent": UA}, timeout=120)
    r.raise_for_status()
    return sorted(set(NIGHT_RE.findall(r.text)))


def in_sample(candid: int) -> bool:
    return zlib.crc32(str(candid).encode()) % 100 == 0


class AlertDecoder:
    """Decodes single-record Avro container files, skipping the schema header when it matches
    one already seen (each alert file repeats a ~25 KB schema; only the 16-byte sync marker is
    unique). A night holds a few header variants, so up to MAX_HEADERS are cached; other files go
    through fastavro.reader."""

    MAX_HEADERS = 16

    def __init__(self):
        self.known: list[tuple[bytes, dict]] = []

    def decode(self, data: bytes) -> dict:
        for prefix, schema in self.known:
            if data.startswith(prefix):
                bio = io.BytesIO(data)
                bio.seek(len(prefix) + SYNC_LEN)
                _varint(bio)  # record count (always 1)
                _varint(bio)  # block size
                return fastavro.schemaless_reader(bio, schema)
        bio = io.BytesIO(data)
        reader = fastavro.reader(bio)
        if reader.codec == "null" and len(self.known) < self.MAX_HEADERS:
            self.known.append((data[: bio.tell() - SYNC_LEN], fastavro.parse_schema(reader.writer_schema)))
        return next(reader)


def _varint(bio: io.BytesIO) -> int:
    shift = acc = 0
    while True:
        c = bio.read(1)[0]
        acc |= (c & 0x7F) << shift
        shift += 7
        if not c & 0x80:
            return acc


def _flatten(alert: dict) -> dict:
    row = dict(alert["candidate"])
    row["objectId"] = alert["objectId"]
    prv = alert.get("prv_candidates") or []
    row["n_prv_det"] = sum(1 for p in prv if p.get("candid") is not None)
    row["n_prv_ul"] = sum(1 for p in prv if p.get("candid") is None)
    row["n_fp_hists"] = len(alert.get("fp_hists") or [])
    return row


class RowBuffer:
    """Collects row dicts and converts them to Arrow every BATCH rows, so a night's one-offs
    (~100k rows of ~110 fields) stay compact in memory instead of living as Python dicts."""

    BATCH = 5_000

    def __init__(self):
        self.rows: list[dict] = []
        self.tables: list[pa.Table] = []
        self.n = 0

    def append(self, row: dict) -> None:
        self.rows.append(row)
        self.n += 1
        if len(self.rows) >= self.BATCH:
            self.tables.append(pa.Table.from_pylist(self.rows))
            self.rows = []

    def write(self, path: Path) -> None:
        if self.rows:
            self.tables.append(pa.Table.from_pylist(self.rows))
            self.rows = []
        if not self.tables:
            return
        table = pa.concat_tables(self.tables, promote_options="permissive")
        tmp = path.with_suffix(".tmp")
        pq.write_table(table, tmp, compression="zstd")
        os.replace(tmp, path)


def process_night(night: str, limit_alerts: int | None = None) -> dict:
    out = OUT / night
    if (out / "done.json").exists():
        return json.loads((out / "done.json").read_text())
    diskguard.ensure_room(EXPECTED_NIGHT_BYTES)
    diskguard.wait_for_memory()
    out.mkdir(parents=True, exist_ok=True)
    url = f"{BASE_URL}ztf_public_{night}.tar.gz"
    t0 = time.time()
    oneoff, sample, pids = RowBuffer(), RowBuffer(), {}
    n_alerts = 0
    dec = AlertDecoder()
    # `gzip -f` passes non-gzip input through unchanged: some zero-alert nights (e.g. Feb 2021)
    # are published as a bare 1,024-byte empty tar under the .tar.gz name.
    proc = subprocess.Popen(f"set -o pipefail; curl -sS --fail -A '{UA}' '{url}' | gzip -dcf", shell=True,
                            stdout=subprocess.PIPE, executable="/bin/bash")
    tar = None
    truncated = False
    try:
        try:
            tar = tarfile.open(fileobj=proc.stdout, mode="r|")
        except tarfile.ReadError as e:
            # Nights with no public alerts are published as empty tarballs: a finished,
            # zero-alert night (curl's exit status below still catches a failed download).
            if "empty file" not in str(e):
                raise
        members = iter(tar or ())
        while True:
            try:
                member = next(members)
            except StopIteration:
                break
            except tarfile.ReadError as e:
                # Some UW tarballs hold a cut-off tar archive inside a complete gzip stream.
                # Alerts before the cut are intact; the night is flagged and excluded from the
                # primary analysis. If the download itself failed, curl's exit status raises below.
                if "unexpected end of data" not in str(e):
                    raise
                truncated = True
                break
            if not member.isfile() or not member.name.endswith(".avro"):
                continue
            try:
                data = tar.extractfile(member).read()
            except tarfile.ReadError as e:
                if "unexpected end of data" not in str(e):
                    raise
                truncated = True
                break
            alert = dec.decode(data)
            n_alerts += 1
            c = alert["candidate"]
            p = pids.get(c["pid"])
            if p is None:
                pids[c["pid"]] = p = {
                    "pid": c["pid"], "jd": c["jd"], "nid": c["nid"], "field": c["field"],
                    "rcid": c["rcid"], "fid": c["fid"], "programid": c["programid"],
                    "exptime": c.get("exptime"), "diffmaglim": c["diffmaglim"],
                    "n_alerts": 0, "n_positive": 0,
                }
            p["n_alerts"] += 1
            pos = c.get("isdiffpos") in ("t", "1")
            p["n_positive"] += pos
            keep_oneoff = pos and c["ndethist"] is not None and c["ndethist"] <= 2
            keep_sample = in_sample(c["candid"])
            if keep_oneoff or keep_sample:
                row = _flatten(alert)
                if keep_oneoff:
                    oneoff.append(row)
                if keep_sample:
                    sample.append(row)
            if limit_alerts and n_alerts >= limit_alerts:
                break
    finally:
        if tar is not None:
            tar.close()
        if limit_alerts:
            proc.kill()
        proc.stdout.close()
        rc = proc.wait()
    # `--fail` plus pipefail semantics: a truncated or failed download must not count as done.
    if not limit_alerts and rc != 0:
        raise RuntimeError(f"curl|gzip exited {rc}")
    oneoff.write(out / "oneoff.parquet")
    sample.write(out / "sample.parquet")
    pid_rows = RowBuffer()
    for p in pids.values():
        pid_rows.append(p)
    pid_rows.write(out / "pids.parquet")
    summary = {
        "night": night, "n_alerts": n_alerts, "n_oneoff": oneoff.n, "n_sample": sample.n,
        "n_pids": len(pids), "seconds": round(time.time() - t0, 1), "partial": bool(limit_alerts),
        "truncated": truncated,
        "kept_bytes": sum(f.stat().st_size for f in out.glob("*.parquet")),
    }
    if not limit_alerts:
        (out / "done.json").write_text(json.dumps(summary))
    return summary


def _worker(night: str) -> tuple[str, dict | str]:
    for attempt in range(4):
        try:
            return night, process_night(night)
        except diskguard.DiskCapExceeded as e:
            return night, f"disk cap: {e}"
        except Exception as e:  # network drop mid-stream: restart the night from the beginning
            log.warning("%s attempt %d failed: %r", night, attempt + 1, e)
            time.sleep(60 * 2**attempt)
    return night, "failed after 4 attempts"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--nights", default="all", help="'all', comma list, or YYYYMMDD-YYYYMMDD range")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--limit-alerts", type=int, default=None, help="pilot: stop each night early, no done marker")
    args = ap.parse_args()
    LOG_DIR.mkdir(exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.FileHandler(LOG_DIR / "stream_uw_alerts.log"), logging.StreamHandler()])
    available = list_nights()
    if args.nights == "all":
        nights = available
    elif "-" in args.nights:
        a, b = args.nights.split("-")
        nights = [n for n in available if a <= n <= b]
    else:
        nights = args.nights.split(",")
    # Tuning nights first, so method tuning (preregistration section 3) can start while the main
    # sample is still downloading.
    todo = sorted((n for n in nights if not (OUT / n / "done.json").exists()),
                  key=lambda n: (not blind.is_tuning(n), n))
    log.info("%d nights requested, %d to do (%d tuning)", len(nights), len(todo),
             sum(map(blind.is_tuning, todo)))
    if args.limit_alerts:
        for n in todo:
            log.info("pilot %s", json.dumps(process_night(n, args.limit_alerts)))
        return
    with mp.Pool(args.workers, maxtasksperchild=1) as pool:
        for night, res in pool.imap_unordered(_worker, todo):
            if isinstance(res, dict):
                log.info("done %s", json.dumps(res))
            else:
                log.error("night %s: %s", night, res)
                if res.startswith("disk cap"):
                    pool.terminate()
                    break


if __name__ == "__main__":
    main()
