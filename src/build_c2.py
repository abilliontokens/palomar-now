"""Build the C2 isolation tables (preregistration section 4 / Amendment 2 rule C2).

For every row of every finished night's ``oneoff.parquet`` (nights with a
``done.json``, truncated ones included) count the *other* rows within 1.5 arcsec
on the sky, from any night, filter or field.  Writes ``data/c2/<night>.parquet``
(``candid``, ``n_neighbours``; NaN where the position is not finite, which C2
fails) and, last, ``data/c2/_manifest.json`` listing the nights included.

The label and shadow runners read their own night's table through
``cuts.C2Table`` and refuse a night that is not in the manifest, so after new
nights arrive re-run this whole script (``src/jobs.sh start c2``).  It is not
resumable: the manifest is deleted first, so a half-built table set cannot be
consumed, and written last.

Memory is bounded by ``cuts.iter_neighbour_bands``: one declination band of
ra/dec at a time, plus one int32 per survey row for the counts.  Only the
``ra``/``dec`` columns are read while counting and ``candid`` while writing.

Usage (server)::

    src/jobs.sh start c2
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq


def _peak_rss_mb() -> float:
    try:
        import resource
    except ImportError:  # Windows (tests): no getrusage
        return float("nan")
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


sys.path.insert(0, str(Path(__file__).resolve().parent))

import cuts  # noqa: E402


def _dec_range(meta: pq.FileMetaData) -> tuple[float, float]:
    """Declination range from the parquet footer (unbounded if unavailable)."""
    col = meta.schema.to_arrow_schema().get_field_index("dec")
    lo, hi = np.inf, -np.inf
    for g in range(meta.num_row_groups):
        st = meta.row_group(g).column(col).statistics
        if st is None or not st.has_min_max:
            return -np.inf, np.inf
        lo, hi = min(lo, float(st.min)), max(hi, float(st.max))
    return lo, hi


def build(root: Path, out_dir: Path, nights: list[str] | None, band_deg: float,
          radius_arcsec: float) -> dict:
    alerts = root / "data" / "alerts"
    if nights is None:
        nights = sorted(p.parent.name for p in alerts.glob("*/done.json"))
    if not nights:
        raise SystemExit("no finished nights")
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = out_dir / cuts.C2_MANIFEST
    manifest_path.unlink(missing_ok=True)  # consumers refuse while rebuilding

    files = []  # (night, path, row offset, n_rows, dec_lo, dec_hi)
    n_total = 0
    rows_per_night = {}
    for n in nights:
        p = alerts / n / "oneoff.parquet"
        if p.exists():  # empty nights (0 alerts) write no parquet
            meta = pq.ParquetFile(p).metadata
            files.append((n, p, n_total, meta.num_rows, *_dec_range(meta)))
            n_total += meta.num_rows
            rows_per_night[n] = meta.num_rows
        else:
            rows_per_night[n] = 0
    print(f"C2 over {len(nights)} nights, {len(files)} files, {n_total} rows, "
          f"radius {radius_arcsec}\", band {band_deg} deg", flush=True)

    counts = np.full(n_total, -1, dtype=np.int32)  # -1: position not finite

    def band_chunks(lo: float, hi: float):
        for _n, p, off, nrow, dlo, dhi in files:
            if nrow == 0 or dhi < lo or dlo >= hi:
                continue
            t = pq.read_table(p, columns=["ra", "dec"])
            yield (np.arange(off, off + nrow, dtype=np.int64),
                   pd.to_numeric(t.column("ra").to_pandas(), errors="coerce").to_numpy(float),
                   pd.to_numeric(t.column("dec").to_pandas(), errors="coerce").to_numpy(float))

    t0 = time.time()
    n_bands = 0
    for idx, cnt in cuts.iter_neighbour_bands(band_chunks, radius_arcsec, band_deg):
        ok = np.isfinite(cnt)
        counts[idx[ok]] = cnt[ok].astype(np.int32)
        n_bands += 1
        print(f"band {n_bands}: {len(idx)} rows, {time.time() - t0:.0f}s, "
              f"peak RSS {_peak_rss_mb():.0f} MB", flush=True)

    for n, p, off, nrow, _lo, _hi in files:
        cand = pq.read_table(p, columns=["candid"]).column("candid").to_numpy()
        c = counts[off:off + nrow].astype(np.float64)
        c[c < 0] = np.nan
        tmp = out_dir / f"{n}.tmp.parquet"
        pq.write_table(pa.table({"candid": cand, "n_neighbours": c}), tmp)
        os.replace(tmp, out_dir / f"{n}.parquet")

    manifest = {
        "built_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "radius_arcsec": radius_arcsec,
        "band_deg": band_deg,
        "n_rows": int(n_total),
        "nights": rows_per_night,
    }
    tmp = manifest_path.with_suffix(".tmp")
    tmp.write_text(json.dumps(manifest))
    os.replace(tmp, manifest_path)
    print(f"wrote {len(files)} tables + manifest ({len(nights)} nights) to {out_dir} in "
          f"{time.time() - t0:.0f}s, peak RSS "
          f"{_peak_rss_mb():.0f} MB", flush=True)
    return manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=".")
    ap.add_argument("--out-dir", default=None, help="default <root>/data/c2")
    ap.add_argument("--nights", nargs="*", default=None,
                    help="restrict to these nights (verification only; default: every finished night)")
    ap.add_argument("--band-deg", type=float, default=5.0)
    ap.add_argument("--radius-arcsec", type=float, default=1.5)
    args = ap.parse_args(argv)
    root = Path(args.root)
    build(root, Path(args.out_dir) if args.out_dir else cuts.c2_dir(root),
          sorted(args.nights) if args.nights else None, args.band_deg, args.radius_arcsec)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
