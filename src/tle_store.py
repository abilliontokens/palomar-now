"""Compact historical TLE store: per-day Parquet snapshots, fast as-of queries.

Source formats (Space-Track, preregistration.md section 2):
  * yearly bundles ``tle<YYYY>.txt.zip`` (2018-2020), one large 2-line text;
  * ``gp_history/<YYYY-MM-DD>.tle.gz`` 7-day windows from 2021-01-01.

Snapshot design
---------------
One Parquet file per UTC day, ``snapshot_YYYYMMDD.parquet``, holding for every
NORAD object the latest TLE set with epoch <= 24:00 of that day (i.e. the
carry-forward state at the *end* of the day): columns ``norad_id`` (int32,
Alpha-5 decoded), ``epoch_jd`` (float64, UTC Julian date), ``line1``,
``line2`` (strings, trailing backslash stripped).

Querying "last epoch <= t, age <= 14 days" at time ``t`` on day D merges two
snapshots: day D-1 (state at start of D) overlaid with day-D rows whose epoch
is <= t.  That gives the exact latest-epoch-<=t set with one small merge, and
objects with no TLE for > 14 days (decayed / retired) drop out via the age
filter.  Duplicate sets collapse naturally (dict keyed by NORAD id).

Build: :func:`build_snapshots` is order-robust (yearly bundles are not
epoch-sorted; gp_history windows are object-sorted): it streams the sources
once into 30-day on-disk buckets, then sweeps each bucket in epoch order
into the carry-forward state, emitting a snapshot copy at each day boundary
in the requested range.  Existing snapshot files are skipped, so a re-run
after interruption only pays the streaming cost, not the writes.

CLI (server, parent runs the full build in tmux later)::

    nice -n 15 ionice -c3 .venv/bin/python -m tle_store build \
        --tle-dir data/tle --out data/tle_snapshots \
        --start 2019-11-01 --end 2021-07-31

Epoch Julian dates are UTC, matching ZTF alert ``jd`` (exposure start) and
the SGP4 convention used in :mod:`satmatch` (TLE epoch and query time in the
same UTC scale; the TT-UTC offset cancels in the propagation interval).
"""
from __future__ import annotations

import argparse
import gzip
import zipfile
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

__all__ = [
    "MAX_AGE_DAYS",
    "alpha5_to_norad",
    "epoch_jd_from_line1",
    "iter_tle_pairs",
    "open_tle_source",
    "build_snapshots",
    "snapshot_path",
    "load_snapshot_day",
    "TLEStore",
]

MAX_AGE_DAYS = 14.0

# Julian date (UTC, 00:00) of Jan 1 for years 1950-2100, for fast epoch parsing.
_YEAR_START_JD: dict[int, float] = {}


def _year_start_jd(year: int) -> float:
    jd = _YEAR_START_JD.get(year)
    if jd is None:
        # JD of Jan 1 00:00 UTC.  date(2000,1,1).toordinal()=730120 and
        # JD(2000-01-01 12:00)=2451545.0, so JD(Jan1 00:00)=ordinal+1721424.5.
        from datetime import date as _date

        jd = _date(year, 1, 1).toordinal() + 1721424.5
        _YEAR_START_JD[year] = jd
    return jd


def alpha5_to_norad(field: str) -> int:
    """Decode a TLE catalogue-number field (cols 3-7) to the NORAD id.

    Handles plain decimal, space-padded, and Alpha-5 encodings (used for
    ids > 99999 in gp_history).  Delegates to sgp4's own Alpha-5 decoder when
    available so the convention matches ``Satrec`` parsing exactly.
    """
    s = field.strip()
    if not s:
        raise ValueError("empty catalogue number field")
    try:
        from sgp4.alpha5 import from_alpha5

        return int(from_alpha5(s))
    except Exception:
        # Fallback: base-36 style Alpha-5 (A=10 .. Z=35 per digit), else decimal.
        if s.isdigit():
            return int(s)
        val = 0
        for ch in s:
            if ch.isdigit():
                d = ord(ch) - 48
            elif "A" <= ch <= "Z":
                d = ord(ch) - 55  # A=10
            else:
                raise ValueError(f"bad Alpha-5 field {field!r}")
            val = val * 36 + d
        return val


def epoch_jd_from_line1(line1: str) -> float:
    """UTC Julian date of a TLE line-1 epoch (cols 19-32: YY + day.fraction)."""
    yy = int(line1[18:20])
    year = 1900 + yy if yy >= 57 else 2000 + yy
    doy_frac = float(line1[20:32])
    return _year_start_jd(year) + doy_frac - 1.0


def _clean(line: str) -> str:
    line = line.rstrip("\r\n")
    if line.endswith("\\"):  # stray trailing backslash seen in yearly bundles
        line = line[:-1]
    return line.rstrip()


def iter_tle_pairs(lines):
    """Yield ``(norad_id, epoch_jd, line1, line2)`` from 2-line TLE text.

    Tolerates blank lines, optional 3rd (name) lines, the stray trailing
    backslash on line 1, and Alpha-5 catalogue numbers.
    """
    pending: str | None = None
    for raw in lines:
        line = _clean(raw)
        if not line:
            continue
        if line.startswith("1 "):
            pending = line
        elif line.startswith("2 ") and pending is not None:
            try:
                norad = alpha5_to_norad(pending[2:7])
                epoch = epoch_jd_from_line1(pending)
            except Exception:
                pending = None
                continue
            yield norad, epoch, pending, line
            pending = None


def open_tle_source(path: Path):
    """Open a .txt.zip / .tle.gz / .txt TLE source as a text line iterable."""
    path = Path(path)
    name = path.name
    if name.endswith(".zip"):
        zf = zipfile.ZipFile(path)
        member = zf.namelist()[0]
        return _ZipLines(zf, member)
    if name.endswith(".gz"):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


class _ZipLines:
    def __init__(self, zf: zipfile.ZipFile, member: str):
        self._zf = zf
        self._member = member

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._zf.close()
        return False

    def __iter__(self):
        with self._zf.open(self._member) as fh:
            for raw in fh:
                yield raw.decode("ascii", "replace")


def snapshot_path(out_dir: Path, day: date) -> Path:
    return Path(out_dir) / f"snapshot_{day.strftime('%Y%m%d')}.parquet"


def _write_snapshot(state: dict, out_dir: Path, day: date) -> Path:
    path = snapshot_path(out_dir, day)
    if path.exists():
        return path
    norads = np.fromiter(state.keys(), dtype=np.int32, count=len(state))
    order = np.argsort(norads)
    epochs = np.empty(len(state), dtype=np.float64)
    line1 = np.empty(len(state), dtype=object)
    line2 = np.empty(len(state), dtype=object)
    for i, (nid, (ep, l1, l2)) in enumerate(state.items()):
        epochs[i] = ep
        line1[i] = l1
        line2[i] = l2
    df = pd.DataFrame(
        {
            "norad_id": norads[order],
            "epoch_jd": epochs[order],
            "line1": line1[order],
            "line2": line2[order],
        }
    )
    tmp = path.with_suffix(".parquet.tmp")
    df.to_parquet(tmp, index=False)
    tmp.replace(path)
    return path


def build_snapshots(
    source_files,
    out_dir: Path,
    start: date,
    end: date,
    keep_chunks: bool = False,
) -> dict:
    """Build per-day snapshots for UTC days ``start``..``end`` inclusive.

    Order-robust two-phase build (the yearly bundles are not epoch-sorted
    and gp_history windows are object-sorted): phase 1 streams every source
    once, keeping pairs with epoch in [start-14d, end+1d) in 30-day on-disk
    buckets; phase 2 sweeps each bucket in epoch order into the
    carry-forward state, emitting a snapshot at each day boundary.  Each
    snapshot holds the latest TLE per object with epoch < next midnight.
    Existing snapshot files are skipped on re-runs (resumable); buckets are
    deleted afterwards unless ``keep_chunks``.  Returns a summary dict.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    start_jd = _year_start_jd(start.year) + (start - date(start.year, 1, 1)).days
    end_jd_excl = _year_start_jd(end.year) + (end - date(end.year, 1, 1)).days + 1.0
    lo_jd = start_jd - MAX_AGE_DAYS
    targets: list[tuple[date, float]] = []
    d = start
    while d <= end:
        targets.append((d, _year_start_jd(d.year) + (d - date(d.year, 1, 1)).days + 1.0))
        d += timedelta(days=1)
    chunk_dir = out_dir / "_build_chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    bucket_days = 30.0

    def bucket_of(epoch: float) -> int:
        return int((epoch - lo_jd) // bucket_days)

    # ---- phase 1: stream sources into bucket part-files
    buffers: dict[int, list] = {}
    part_no: dict[int, int] = {}
    n_pairs = n_kept = 0

    def flush(b: int):
        rows = buffers[b]
        if not rows:
            return
        df = pd.DataFrame(rows, columns=["norad_id", "epoch_jd", "line1", "line2"])
        part_no[b] = part_no.get(b, 0) + 1
        df.to_parquet(chunk_dir / f"bucket_{b:04d}_part{part_no[b]:03d}.parquet", index=False)
        buffers[b] = []

    for src in source_files:
        with open_tle_source(Path(src)) as fh:
            for norad, epoch, l1, l2 in iter_tle_pairs(fh):
                n_pairs += 1
                if not (lo_jd <= epoch < end_jd_excl):
                    continue
                n_kept += 1
                b = bucket_of(epoch)
                buf = buffers.setdefault(b, [])
                buf.append((norad, epoch, l1, l2))
                if len(buf) >= 200_000:
                    flush(b)
    for b in list(buffers):
        flush(b)
    buffers.clear()

    # ---- phase 2: sweep buckets in epoch order, emitting day snapshots
    state: dict[int, tuple[float, str, str]] = {}
    ti = 0
    written = skipped = 0

    def emit_upto(epoch_exclusive: float):
        nonlocal ti, written, skipped
        while ti < len(targets) and targets[ti][1] <= epoch_exclusive:
            day = targets[ti][0]
            if snapshot_path(out_dir, day).exists():
                skipped += 1
            else:
                _write_snapshot(state, out_dir, day)
                written += 1
            ti += 1

    n_buckets = bucket_of(end_jd_excl - 1e-9) + 1
    for b in range(n_buckets + 1):
        parts = sorted(chunk_dir.glob(f"bucket_{b:04d}_part*.parquet"))
        if parts:
            df = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
            order = np.argsort(df.epoch_jd.values, kind="stable")
            df = df.iloc[order]
            for r in df.itertuples(index=False):
                ep = float(r.epoch_jd)
                emit_upto(ep)
                nid = int(r.norad_id)
                cur = state.get(nid)
                if cur is None or ep >= cur[0]:
                    state[nid] = (ep, r.line1, r.line2)
        emit_upto(lo_jd + (b + 1) * bucket_days)
    emit_upto(np.inf)
    if not keep_chunks:
        for p in chunk_dir.glob("*.parquet"):
            p.unlink()
        try:
            chunk_dir.rmdir()
        except OSError:
            pass
    return {
        "n_pairs_seen": n_pairs,
        "n_pairs_in_range": n_kept,
        "objects_in_final_state": len(state),
        "days_written": written,
        "days_skipped_existing": skipped,
    }


def load_snapshot_day(out_dir: Path, day: date) -> pd.DataFrame:
    path = snapshot_path(out_dir, day)
    if not path.exists():
        raise FileNotFoundError(
            f"missing TLE snapshot {path}; build it first "
            f"(python -m tle_store build --out {out_dir} --start {day} --end {day})"
        )
    return pd.read_parquet(path)


class TLEStore:
    """As-of TLE queries from per-day snapshots in ``out_dir``."""

    def __init__(self, out_dir: Path):
        self.out_dir = Path(out_dir)
        self._cache: dict[date, pd.DataFrame] = {}

    def _day(self, day: date) -> pd.DataFrame:
        if day not in self._cache:
            self._cache[day] = load_snapshot_day(self.out_dir, day)
        return self._cache[day]

    def asof(self, jd: float, max_age_days: float = MAX_AGE_DAYS) -> dict:
        """Latest TLE per object with epoch <= jd and age <= max_age_days.

        Returns dict of arrays: norad_id, epoch_jd, line1, line2 (lists).
        """
        from astropy.time import Time

        day = Time(jd, format="jd", scale="utc").to_datetime().date()
        prev = self._day(day - timedelta(days=1))
        cur = self._day(day)
        state = {
            int(r.norad_id): (float(r.epoch_jd), r.line1, r.line2)
            for r in prev.itertuples(index=False)
        }
        for r in cur.itertuples(index=False):
            if float(r.epoch_jd) <= jd:
                state[int(r.norad_id)] = (float(r.epoch_jd), r.line1, r.line2)
        lo = jd - max_age_days
        norads, epochs, l1s, l2s = [], [], [], []
        for nid, (ep, l1, l2) in state.items():
            if lo <= ep <= jd:
                norads.append(nid)
                epochs.append(ep)
                l1s.append(l1)
                l2s.append(l2)
        order = np.argsort(norads)
        return {
            "norad_id": np.asarray(norads, dtype=np.int64)[order],
            "epoch_jd": np.asarray(epochs, dtype=np.float64)[order],
            "line1": [l1s[i] for i in order],
            "line2": [l2s[i] for i in order],
            "asof_jd": float(jd),
            "snapshot_day": day.isoformat(),
        }


def _default_sources(tle_dir: Path, start: date, end: date) -> list[Path]:
    files: list[Path] = []
    zips = sorted((Path(tle_dir) / "zips").glob("tle*.txt.zip")) if (Path(tle_dir) / "zips").exists() else []
    for z in zips:
        try:
            year = int(z.name[3:7])
        except ValueError:
            continue
        if date(year, 1, 1) <= end and date(year, 12, 31) >= start - timedelta(days=30):
            files.append(z)
    gp = Path(tle_dir) / "gp_history"
    if gp.exists():
        for f in sorted(gp.glob("*.tle.gz")):
            try:
                fstart = date.fromisoformat(f.name[:10])
            except ValueError:
                continue
            if fstart <= end and fstart + timedelta(days=7) >= start - timedelta(days=30):
                files.append(f)
    return files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="build per-day snapshots (resumable)")
    b.add_argument("--tle-dir", default="data/tle")
    b.add_argument("--out", default="data/tle_snapshots")
    b.add_argument("--start", required=True, help="YYYY-MM-DD (first snapshot day)")
    b.add_argument("--end", required=True, help="YYYY-MM-DD (last snapshot day)")
    args = ap.parse_args(argv)
    start = date.fromisoformat(args.start)
    end = date.fromisoformat(args.end)
    sources = _default_sources(Path(args.tle_dir), start, end)
    print(f"sources ({len(sources)}): {[str(s) for s in sources]}", flush=True)
    summary = build_snapshots(sources, Path(args.out), start, end)
    print(summary, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
