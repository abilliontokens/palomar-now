"""Fetch POSS-I plate headers from the IRSA bulk DSS archive.

Provenance (see docs/q4_poss1.md): the STScI Digitized Sky Survey
POSSI-E full-plate scans are served one file per plate by IRSA at

    https://irsa.ipac.caltech.edu/data/DSS/images/dss1red/dss1red_<PLATE>.fits

(374 MB per plate).  Only the header is needed, and every POSS-I header
ends within the first four 2880-byte FITS blocks, so this fetcher issues
an HTTP Range request for bytes 0-11519 (11.5 KB) per plate instead of
downloading the plate.  Requests are paced at ~1 per second
(``--rate-s``, default 1.05 s spacing) to be gentle with the archive.

The plate list is the IRSA directory index (all XE plates, 932 at run
time) with the catalogue plates (``Name`` column of the VASCO-ML
catalogue, 635 plates) fetched first.  Output is JSON-lines, one header
record per line; the fetcher is resumable - plates already present in
the output file are skipped, so an interrupted run continues where it
stopped.  `poss1.build_plate_table` consumes this file.

Usage:
    python fetch_poss1_headers.py \
        --catalogue data/poss1/VASCO-ML/data/vasco_catalog_v2.0.0.csv \
        --out data/poss1/headers.jsonl
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import time
import urllib.request
from pathlib import Path

INDEX_URL = "https://irsa.ipac.caltech.edu/data/DSS/images/dss1red/"
HEADER_BYTES = 11520  # four FITS blocks; the header END card is within these

HEADER_KEYS = [
    "REGION", "PLATEID", "PLTLABEL", "SURVEY",
    "PLATERA", "PLATEDEC", "PLTRAH", "PLTRAM", "PLTRAS",
    "PLTDECSN", "PLTDECD", "PLTDECM", "PLTDECS",
    "DATE-OBS", "EXPOSURE", "PLTSIZEX", "PLTSIZEY", "PLTSCALE",
    "EQUINOX", "NAXIS1", "NAXIS2", "XPIXELSZ", "YPIXELSZ",
    "EMULSION", "FILTER",
]


def parse_header(data: bytes) -> dict:
    """Parse the primary FITS header cards from the first blocks of a file."""
    cards = {}
    for i in range(0, len(data) - 79, 80):
        card = data[i:i + 80].decode("ascii", "ignore")
        key = card[:8].strip()
        if key == "END":
            break
        if len(card) > 10 and card[8:10] == "= ":
            value = card[10:].split("/")[0].strip()
            if value.startswith("'"):
                value = value.strip("'").strip()
            else:
                try:
                    value = float(value)
                except ValueError:
                    pass
                if isinstance(value, float) and value == int(value) and abs(value) < 1e15:
                    value = int(value)
            cards[key] = value
    return cards


def fetch_header(plate: str, index_url: str = INDEX_URL, timeout: float = 60.0) -> dict:
    """Fetch one plate's header record via a Range request."""
    url = f"{index_url}dss1red_{plate}.fits"
    req = urllib.request.Request(url, headers={"Range": f"bytes=0-{HEADER_BYTES - 1}"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    cards = parse_header(data)
    rec = {k: cards.get(k) for k in HEADER_KEYS}
    rec["fetch_url"] = url
    rec["header_bytes_fetched"] = HEADER_BYTES
    return rec


def catalogue_plates(catalogue: Path) -> list[str]:
    """Sorted unique plate names (``Name`` column) of the transient catalogue."""
    with open(catalogue, newline="") as f:
        return sorted({row["Name"] for row in csv.DictReader(f)})


def index_plates(index_url: str = INDEX_URL, timeout: float = 60.0) -> list[str]:
    """All plate names in the IRSA bulk index (XE*), sorted."""
    with urllib.request.urlopen(index_url, timeout=timeout) as resp:
        html = resp.read().decode("utf-8", "ignore")
    return sorted(set(re.findall(r"dss1red_(XE\d+)\.fits", html)))


def fetch_all(catalogue: Path, out: Path, rate_s: float = 1.05,
              index_url: str = INDEX_URL, limit: int | None = None) -> dict:
    """Fetch headers for the catalogue plates first, then every index plate.

    Resumable: plates already in ``out`` are skipped.  Returns counts.
    """
    need = catalogue_plates(catalogue)
    have_index = index_plates(index_url)
    missing = [p for p in need if p not in have_index]
    todo = need + [p for p in have_index if p not in need]
    if missing:
        print(f"warning: {len(missing)} catalogue plates absent from index: {missing[:5]}")
    if limit is not None:
        todo = todo[:limit]

    done = set()
    if out.exists():
        for line in out.read_text().splitlines():
            try:
                done.add(json.loads(line)["REGION"])
            except (ValueError, KeyError):
                pass
    print(f"catalogue plates {len(need)}, index plates {len(have_index)}, already fetched {len(done)}")

    fetched = 0
    with open(out, "a") as f:
        for i, plate in enumerate(todo):
            if plate in done:
                continue
            try:
                rec = fetch_header(plate, index_url)
                f.write(json.dumps(rec) + "\n")
                f.flush()
                fetched += 1
                if fetched % 25 == 0:
                    print(f"{fetched} fetched, latest {plate} DATE-OBS={rec.get('DATE-OBS')}")
            except Exception as e:  # keep going; rerun resumes past failures
                print(f"ERROR {plate}: {e}")
            time.sleep(rate_s)
    print(f"done: {fetched} new records in {out}")
    return {"catalogue_plates": len(need), "index_plates": len(have_index), "fetched": fetched}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--catalogue", type=Path, required=True,
                    help="vasco_catalog_v2.0.0.csv (plate names taken from its Name column)")
    ap.add_argument("--out", type=Path, required=True, help="output JSON-lines header file")
    ap.add_argument("--rate-s", type=float, default=1.05, help="seconds between requests (default 1.05)")
    ap.add_argument("--index-url", default=INDEX_URL, help="IRSA bulk DSS index URL")
    ap.add_argument("--limit", type=int, default=None, help="only fetch the first N plates (testing)")
    args = ap.parse_args(argv)
    fetch_all(args.catalogue, args.out, rate_s=args.rate_s, index_url=args.index_url, limit=args.limit)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
