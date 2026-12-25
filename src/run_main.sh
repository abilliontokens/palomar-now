#!/usr/bin/env bash
# The confirmatory run: main-sample nights only. Tuning nights are not part of the main
# sample (preregistration.md section 3), and --open-main alone would add them.
cd "$(dirname "$0")/.."
N=$(PYTHONPATH=src .venv/bin/python -c '
from pathlib import Path
import blind
print(" ".join(sorted(p.parent.name for p in Path("data/alerts").glob("*/done.json") if not blind.is_tuning(p.parent.name))))')
OMP_NUM_THREADS=4 exec /usr/bin/time -v .venv/bin/python src/run_shadow_test.py --root . --tag main_shadow \
  --open-main --n-boot 10000 --workers 6 --coverage-cache results/coverage_main_shadow.parquet \
  --write-flashes --nights $N
