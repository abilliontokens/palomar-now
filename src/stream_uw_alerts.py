"""Stream ZTF public alert tarballs from UW, filter in memory, keep derived tables only.

Raw tarballs are never written to disk: the file is read in 32 MB HTTP range requests (a dropped
connection resumes from the same byte), decompressed in memory and read as a tar stream, and every
alert is parsed on the fly. Per night, under data/alerts/<YYYYMMDD>/:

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
import queue
import tarfile
import threading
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


class RangeReader(io.RawIOBase):
    """Reads a remote file sequentially in CHUNK-byte HTTP range requests. A dropped or short
    chunk is re-requested from the same offset, so a connection drop late in an 18 GB night
    costs one chunk instead of the whole night. A background thread fetches up to PREFETCH chunks
    ahead, so downloading overlaps parsing; at most (PREFETCH + 1) x CHUNK bytes are in memory."""

    CHUNK = 32 * 1024**2
    PREFETCH = 2
    RETRIES = 8

    def __init__(self, url: str, session: requests.Session):
        self.url, self.s = url, session
        r = self.s.head(url, timeout=120, allow_redirects=True)
        r.raise_for_status()
        length = r.headers.get("Content-Length")
        if length is None:  # UW sends none for a 0-byte tarball (e.g. 20260202)
            with self.s.get(url, timeout=120, stream=True) as body:
                body.raise_for_status()
                if next(body.iter_content(1), b""):
                    raise IOError(f"{url}: no Content-Length on a non-empty file")
            length = 0
        self.size = int(length)
        self.pos = 0
        self.buf = memoryview(b"")
        self.reconnects = 0
        self.queue: queue.Queue = queue.Queue(maxsize=self.PREFETCH)
        self.stop = threading.Event()
        self.thread = threading.Thread(target=self._producer, daemon=True)
        self.thread.start()

    def readable(self) -> bool:
        return True

    def _fetch(self, start: int) -> bytes:
        end = min(start + self.CHUNK, self.size) - 1
        for attempt in range(self.RETRIES):
            try:
                r = self.s.get(self.url, headers={"Range": f"bytes={start}-{end}"}, timeout=300)
                r.raise_for_status()
                data = r.content
                if r.status_code == 206 and len(data) == end - start + 1:
                    return data
                if r.status_code == 200 and start == 0 and len(data) == self.size:
                    return data  # server ignored Range on a small file
                raise IOError(f"range {start}-{end}: status {r.status_code}, {len(data)} bytes")
            except (requests.RequestException, IOError) as e:
                self.reconnects += 1
                log.warning("%s bytes %d-%d attempt %d: %r", self.url.rsplit("/", 1)[-1], start, end,
                            attempt + 1, e)
                if self.stop.wait(min(300, 10 * 2**attempt)):
                    break
        raise IOError(f"{self.url}: range {start}-{end} failed")

    def _producer(self) -> None:
        start = 0
        try:
            while start < self.size and not self.stop.is_set():
                data = self._fetch(start)
                start += len(data)
                while not self.stop.is_set():
                    try:
                        self.queue.put(data, timeout=1)
                        break
                    except queue.Full:
                        pass
        except Exception as e:  # handed to the reader, which raises it
            self.queue.put(e)

    def readinto(self, b) -> int:
        if not self.buf:
            if self.pos >= self.size:
                return 0
            item = self.queue.get()
            if isinstance(item, Exception):
                raise item
            self.buf = memoryview(item)
        n = min(len(b), len(self.buf))
        b[:n] = self.buf[:n]
        self.buf = self.buf[n:]
        self.pos += n
        return n

    def close(self) -> None:
        self.stop.set()
        super().close()


class Gunzip(io.RawIOBase):
    """Decompresses a (possibly multi-member) gzip stream; input without the gzip magic is
    passed through unchanged (some zero-alert nights are a bare 1,024-byte empty tar named
    .tar.gz). A gzip stream that ends early raises, so a damaged download never counts as done."""

    def __init__(self, raw: io.RawIOBase):
        self.raw = raw
        head = raw.read(2) or b""
        self.gz = head == b"\x1f\x8b"
        self.d = zlib.decompressobj(31) if self.gz else None
        self.pending = self.d.decompress(head) if self.gz else head
        self.done = False

    def readable(self) -> bool:
        return True

    def readinto(self, b) -> int:
        while not self.pending and not self.done:
            data = self.raw.read(1 << 20)
            if not data:
                if self.gz and not self.d.eof:
                    raise IOError("gzip stream ended early")
                self.done = True
                break
            if not self.gz:
                self.pending = data
                continue
            out = self.d.decompress(data)
            while self.d.eof and self.d.unused_data:  # next gzip member
                rest = self.d.unused_data
                self.d = zlib.decompressobj(31)
                out += self.d.decompress(rest)
            self.pending = out
        n = min(len(b), len(self.pending))
        b[:n] = self.pending[:n]
        self.pending = self.pending[n:]
        return n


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
    session = requests.Session()
    session.headers["User-Agent"] = UA
    source = RangeReader(url, session)
    stream = io.BufferedReader(Gunzip(source), 1 << 20)
    tar = None
    truncated = False
    try:
        try:
            tar = tarfile.open(fileobj=stream, mode="r|")
        except tarfile.ReadError as e:
            # Nights with no public alerts are published as empty tarballs: a finished,
            # zero-alert night.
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
                # primary analysis. The download itself is complete (RangeReader read every byte).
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
        if not limit_alerts:
            while stream.read(1 << 20):  # tar padding after the end-of-archive marker
                pass
    finally:
        if tar is not None:
            tar.close()
        source.close()
        session.close()
    if not limit_alerts and source.pos != source.size:
        raise RuntimeError(f"read {source.pos} of {source.size} bytes")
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
