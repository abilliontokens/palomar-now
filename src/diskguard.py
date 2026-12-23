"""Disk guard: refuse new downloads once the project folder exceeds its cap.

Usage:
    python src/diskguard.py            # check, exit 1 if over cap
    python src/diskguard.py --report   # print usage only

Cap comes from PALOMAR_DISK_CAP_GB (default: 200 on Linux/server, 100 on Windows/PC).
New downloads are refused once usage would pass 95% of the cap (plan rule 7), leaving headroom
for derived tables written during processing.
Download scripts call `ensure_room(expected_bytes)` before each batch.

`wait_for_memory()` is the RAM counterpart: workers call it before starting a unit of work and
wait while the shared server has less than PN_MIN_FREE_GB (default 8) of available memory.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_CAP_GB = 100 if os.name == "nt" else 200
REFUSE_FRACTION = 0.95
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
    """Raise DiskCapExceeded if writing expected_bytes would pass 95% of the cap. Returns bytes left before refusal."""
    used, limit = used_bytes(root), int(cap_bytes() * REFUSE_FRACTION)
    if used + expected_bytes > limit:
        raise DiskCapExceeded(
            f"project uses {used / 1024**3:.2f} GB, +{expected_bytes / 1024**3:.2f} GB would pass "
            f"{REFUSE_FRACTION:.0%} of cap ({limit / 1024**3:.0f} GB)"
        )
    return limit - used - expected_bytes


def available_memory_gb() -> float | None:
    """MemAvailable from /proc/meminfo in GiB; None where /proc is absent (Windows)."""
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) / 1024**2
    except OSError:
        return None
    return None


def wait_for_memory(min_gb: float | None = None, poll_s: float = 30.0) -> None:
    """Block until the machine has at least min_gb of available memory, so jobs back off
    instead of adding pressure while other users' jobs need the RAM."""
    need = float(os.environ.get("PN_MIN_FREE_GB", 8)) if min_gb is None else min_gb
    while (avail := available_memory_gb()) is not None and avail < need:
        time.sleep(poll_s)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--root", type=Path, default=ROOT)
    args = ap.parse_args()
    used, cap = used_bytes(args.root), cap_bytes()
    print(f"{args.root}: {used / 1024**3:.2f} GB used of {cap / 1024**3:.0f} GB cap ({100 * used / cap:.1f}%)")
    if args.report:
        return 0
    return 0 if used <= cap * REFUSE_FRACTION else 1


if __name__ == "__main__":
    sys.exit(main())
