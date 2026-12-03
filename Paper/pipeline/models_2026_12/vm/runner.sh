#!/usr/bin/env bash
# Queue runner of the December 2026 expected-count model runs (one VM, one or several models).
# Runs, for each model of $1 in turn, every stage script of code/queue/*.sh (synchronised from GCS before each
# stage, so that stages can be added while the machine works) that has no exit file yet in ~/models_2026_12/MODEL/logs.
# Stops when code/queue/CLOSE exists and nothing is pending, or after 60 min without a pending stage; the machine
# then powers itself off, and after 8.5 h in any case. Everything is written under ~/models_2026_12 and
# gs://genetics-gym-final/extra_methods/models_2026_12; nothing else is touched.
# Usage: runner.sh "MODEL [MODEL ...]"
set -uo pipefail
(sleep 30600; sudo poweroff) > /dev/null 2>&1 &
ROOT=~/models_2026_12
GCS=gs://genetics-gym-final/extra_methods/models_2026_12
HOST=$(hostname)
mkdir -p "$ROOT/code"
status() {
  echo "$(date -u +%FT%TZ) $*" >> "$ROOT/status"
  gcloud storage cp "$ROOT/status" "$GCS/status/$HOST.txt" > /dev/null 2>&1
}
status "runner start: $1"
idle=0
while true; do
  gcloud storage rsync -r "$GCS/code" "$ROOT/code" > /dev/null 2>&1
  next=""
  for MODEL in $1; do
    for f in $(ls "$ROOT"/code/queue/*.sh 2> /dev/null | sort); do
      n=$(basename "$f" .sh)
      [ -f "$ROOT/$MODEL/logs/$n.exit" ] || { next=$f; break 2; }
    done
  done
  if [ -n "$next" ]; then
    W=$ROOT/$MODEL
    mkdir -p "$W/logs"
    status "$MODEL $n start"
    MODEL=$MODEL W=$W ROOT=$ROOT GCS=$GCS bash "$next" > "$W/logs/$n.log" 2>&1
    rc=$?
    echo $rc > "$W/logs/$n.exit"
    status "$MODEL $n exit $rc"
    gcloud storage rsync -r "$W/logs" "$GCS/$MODEL/logs" > /dev/null 2>&1
    idle=0
  elif [ -f "$ROOT/code/queue/CLOSE" ]; then
    break
  else
    sleep 20
    idle=$((idle + 20))
    [ $idle -ge 3600 ] && { status "idle for 60 min"; break; }
  fi
done
status "finished, power off in 5 min"
sleep 300
sudo poweroff
