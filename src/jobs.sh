#!/usr/bin/env bash
# Start, stop and inspect the long-running Palomar Now jobs on the server.
#
# Every job runs in its own tmux session named pn-<job> AND inside its own systemd scope
# (pn-<job>.scope) with a hard memory cap. If a job outgrows its cap the kernel kills that job
# only; it can no longer push the shared server into swap thrashing (2026-12-22 outage).
# Every job is resumable, so stop/start loses at most the units in flight.
#
#   src/jobs.sh start alerts|irsa|tle|tlesnap|c2|labels|all
#   src/jobs.sh stop  <job>|all
#   src/jobs.sh run   <name> <mem> -- <command...>   # any ad-hoc heavy job, e.g. 6G
#   src/jobs.sh status
#
# Caps (MemoryMax per job; swap use per job limited to PN_SWAP_MAX, default 1G) are below.
set -u
cd "$(dirname "$0")/.."
PY=.venv/bin/python
mkdir -p logs

cmd_for() {
  case "$1" in
    alerts) echo "nice -n 15 ionice -c3 $PY src/stream_uw_alerts.py --nights all --workers ${PN_WORKERS:-4}" ;;
    irsa)   echo "nice -n 15 $PY src/fetch_irsa_meta.py --start 2018-03" ;;
    tle)    echo "nice -n 15 $PY src/fetch_spacetrack.py --start 2021-01-01 && nice -n 15 $PY src/fetch_spacetrack.py --satcat" ;;
    # Day snapshots of the latest TLE per object, through the end of the last gp_history week.
    tlesnap) last=$(ls data/tle/gp_history/*.tle.gz | sort | tail -n 1 | xargs basename | cut -c1-10)
             end=$(date -d "$last + 7 days" +%F)
             echo "(cd src && nice -n 15 ionice -c3 ../$PY -m tle_store build --tle-dir ../data/tle --out ../data/tle_snapshots --start 2018-05-31 --end $end)" ;;
    # C2 isolation counts for every finished night -> data/c2 (build_c2.py). Not resumable: rerun
    # whole after new nights arrive; the label/shadow runners refuse nights missing from its manifest.
    c2) echo "nice -n 15 ionice -c3 $PY src/build_c2.py" ;;
    # After the freeze (Amendment 2): rebuild data/c2, then asteroid and satellite labels for
    # exactly the nights in its manifest (the download keeps adding nights; the labellers refuse
    # nights missing from the manifest). Resumable; rerun until the download is complete.
    # kete labelling: 3 workers hit the 12G cap (OOM-killed 2026-12-23), so 2.
    labels) echo "nice -n 15 ionice -c3 $PY src/build_c2.py && N=\$($PY -c 'import json; print(\" \".join(json.load(open(\"data/c2/_manifest.json\"))[\"nights\"]))') && OMP_NUM_THREADS=1 nice -n 15 ionice -c3 $PY src/run_astlabel.py --open-main --workers 2 --nights \$N && nice -n 15 ionice -c3 $PY src/run_satlabel.py --open-main --workers 2 --nights \$N" ;;
    *) echo "unknown job $1" >&2; return 1 ;;
  esac
}

mem_for() {
  case "$1" in
    alerts) echo "${PN_ALERTS_MEM:-8G}" ;;   # ~1-1.5 GB per worker at the busiest nights
    tlesnap) echo 6G ;;
    c2) echo 8G ;;
    labels) echo 12G ;;  # kete workers use 2-4.6 GB each; satlabel needs ~4 GB per worker on large nights
    *) echo 2G ;;
  esac
}

jobs_of() { if [ "$1" = all ]; then echo alerts irsa tle; else echo "$1"; fi; }

# Launch "$3" in tmux session pn-$1 inside a transient systemd scope capped at $2 of RAM.
launch() {
  local name=$1 mem=$2 cmd=$3
  if tmux has-session -t "pn-$name" 2>/dev/null; then echo "pn-$name already running"; return; fi
  local scope="sudo -n systemd-run --scope --quiet --unit=pn-$name-$(date +%s)"
  scope+=" -p MemoryMax=$mem -p MemorySwapMax=${PN_SWAP_MAX:-1G}"
  scope+=" --uid=$(id -u) --gid=$(id -g) --working-directory=$PWD"
  scope+=" --setenv=HOME=$HOME --setenv=PATH=$PATH"
  tmux new-session -d -s "pn-$name" "$scope bash -c $(printf %q "$cmd") >> logs/$name.console 2>&1"
  echo "started pn-$name (MemoryMax=$mem)"
}

case "${1:-status}" in
  start)
    for j in $(jobs_of "${2:?job}"); do launch "$j" "$(mem_for "$j")" "$(cmd_for "$j")"; done ;;
  run)
    name=${2:?name}; mem=${3:?mem}; shift 3; [ "${1:-}" = "--" ] && shift
    launch "$name" "$mem" "$*" ;;
  stop)
    for j in $(if [ "${2:?job}" = all ]; then tmux ls -F '#S' 2>/dev/null | sed -n 's/^pn-//p'; else echo "$2"; fi); do
      # Kill the session's process tree (pool workers, curl, gzip) by walking from the pane pid.
      pane=$(tmux list-panes -t "pn-$j" -F '#{pane_pid}' 2>/dev/null) || { echo "pn-$j not running"; continue; }
      pkill -TERM -g "$(ps -o pgid= -p "$pane" | tr -d ' ')" 2>/dev/null
      tmux kill-session -t "pn-$j" 2>/dev/null
      echo "stopped pn-$j"
    done ;;
  status)
    tmux ls 2>/dev/null | grep '^pn-' || echo "no pn- sessions"
    systemctl list-units --type=scope --state=active --plain --no-legend 'pn-*' 2>/dev/null | while read -r unit _; do
      echo "$unit memory $(systemctl show -p MemoryCurrent --value "$unit" | numfmt --to=iec) of $(systemctl show -p MemoryMax --value "$unit" | numfmt --to=iec)"
    done
    free -g | sed -n 1,3p
    echo "alerts nights done: $(ls data/alerts/*/done.json 2>/dev/null | wc -l)"
    echo "irsa chunks done:   $(ls data/irsa_meta/*.parquet 2>/dev/null | wc -l)"
    echo "tle windows done:   $(ls data/tle/gp_history/*.tle.gz 2>/dev/null | wc -l)"
    $PY src/diskguard.py --report
    for f in logs/stream_uw_alerts.log logs/fetch_irsa_meta.log logs/fetch_spacetrack.log; do
      [ -f "$f" ] && { echo "== $f"; tail -n 2 "$f"; }
    done
    echo "errors in stream log: $(grep -c ERROR logs/stream_uw_alerts.log 2>/dev/null)" ;;
esac
