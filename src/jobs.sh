#!/usr/bin/env bash
# Start, stop and inspect the long-running Palomar Now jobs on the server.
# Each job runs in its own tmux session named pn-<job>; every job is resumable, so stop/start
# loses at most the units in flight.
#   src/jobs.sh start alerts|irsa|tle|all
#   src/jobs.sh stop  alerts|irsa|tle|all
#   src/jobs.sh status
set -u
cd "$(dirname "$0")/.."
PY=.venv/bin/python
mkdir -p logs

cmd_for() {
  case "$1" in
    alerts) echo "nice -n 15 ionice -c3 $PY src/stream_uw_alerts.py --nights all --workers ${PN_WORKERS:-6}" ;;
    irsa)   echo "nice -n 15 $PY src/fetch_irsa_meta.py --start 2018-03" ;;
    tle)    echo "nice -n 15 $PY src/fetch_spacetrack.py --start 2021-01-01 && nice -n 15 $PY src/fetch_spacetrack.py --satcat" ;;
    # Day snapshots of the latest TLE per object, through the end of the last gp_history week.
    tlesnap) last=$(ls data/tle/gp_history/*.tle.gz | sort | tail -n 1 | xargs basename | cut -c1-10)
             end=$(date -d "$last + 7 days" +%F)
             echo "(cd src && nice -n 15 ionice -c3 ../$PY -m tle_store build --tle-dir ../data/tle --out ../data/tle_snapshots --start 2018-05-31 --end $end)" ;;
    *) echo "unknown job $1" >&2; return 1 ;;
  esac
}

jobs_of() { if [ "$1" = all ]; then echo alerts irsa tle; else echo "$1"; fi; }

case "${1:-status}" in
  start)
    for j in $(jobs_of "${2:?job}"); do
      if tmux has-session -t "pn-$j" 2>/dev/null; then echo "pn-$j already running"; continue; fi
      tmux new-session -d -s "pn-$j" "$(cmd_for "$j") >> logs/$j.console 2>&1"
      echo "started pn-$j"
    done ;;
  stop)
    for j in $(jobs_of "${2:?job}"); do
      # Kill the session's process tree (pool workers, curl, gzip) by walking from the pane pid.
      pane=$(tmux list-panes -t "pn-$j" -F '#{pane_pid}' 2>/dev/null) || { echo "pn-$j not running"; continue; }
      pkill -TERM -g "$(ps -o pgid= -p "$pane" | tr -d ' ')" 2>/dev/null
      tmux kill-session -t "pn-$j" 2>/dev/null
      echo "stopped pn-$j"
    done ;;
  status)
    tmux ls 2>/dev/null | grep '^pn-' || echo "no pn- sessions"
    echo "alerts nights done: $(ls data/alerts/*/done.json 2>/dev/null | wc -l)"
    echo "irsa chunks done:   $(ls data/irsa_meta/*.parquet 2>/dev/null | wc -l)"
    echo "tle windows done:   $(ls data/tle/gp_history/*.tle.gz 2>/dev/null | wc -l)"
    $PY src/diskguard.py --report
    for f in logs/stream_uw_alerts.log logs/fetch_irsa_meta.log logs/fetch_spacetrack.log; do
      [ -f "$f" ] && { echo "== $f"; tail -n 2 "$f"; }
    done
    echo "errors in stream log: $(grep -c ERROR logs/stream_uw_alerts.log 2>/dev/null)" ;;
esac
