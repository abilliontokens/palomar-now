#!/usr/bin/env bash
# label_part.sh <labeller.py> <workers>: label every night of the current C2 manifest (resumable).
cd "$(dirname "$0")/.."
N=$(.venv/bin/python -c 'import json; print(" ".join(json.load(open("data/c2/_manifest.json"))["nights"]))')
OMP_NUM_THREADS=1 exec nice -n 15 ionice -c3 .venv/bin/python "src/$1" --open-main --workers "$2" --nights $N
