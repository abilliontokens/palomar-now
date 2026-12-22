"""Disk guard: refuse new downloads once the project folder exceeds its cap.

Usage:
    python src/diskguard.py            # check, exit 1 if over cap
    python src/diskguard.py --report   # print usage only

Cap comes from PALOMAR_DISK_CAP_GB (default: 200 on Linux/server, 100 on Windows/PC).
Download scripts call `ensure_room(expected_bytes)` before each batch.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CAP_GB = 100 if os.name == "nt" else 200
SKIP = {".venv", ".git"}


def cap_bytes() -> int:
    return int(float(os.environ.get("PALOMAR_DISK_CAP_GB", DEFAULT_CAP_GB)) * 1024**3)


def used_bytes(root: Path = ROOT) -> int:
    total = 0
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP]
        for name in filenames:
            try:
                total += os.lstat(os.path.join(dirpath, name)).st_size
            except OSError:
                pass
    return total


class DiskCapExceeded(RuntimeError):
    pass


def ensure_room(expected_bytes: int = 0, root: Path = ROOT) -> int:
    """Raise DiskCapExceeded if writing expected_bytes would pass the cap. Returns bytes free under cap."""
    used, cap = used_bytes(root), cap_bytes()
    if used + expected_bytes > cap:
        raise DiskCapExceeded(
            f"project uses {used / 1024**3:.2f} GB, +{expected_bytes / 1024**3:.2f} GB would pass cap {cap / 1024**3:.0f} GB"
        )
    return cap - used - expected_bytes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--root", type=Path, default=ROOT)
    args = ap.parse_args()
    used, cap = used_bytes(args.root), cap_bytes()
    print(f"{args.root}: {used / 1024**3:.2f} GB used of {cap / 1024**3:.0f} GB cap ({100 * used / cap:.1f}%)")
    if args.report:
        return 0
    return 0 if used <= cap else 1


if __name__ == "__main__":
    sys.exit(main())
