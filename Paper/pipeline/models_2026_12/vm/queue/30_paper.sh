#!/usr/bin/env bash
# `ggym paper`: every panel at the top 5%, then Fig. 5 at the top 10% and 1% (Supplementary Figs 15, 16).
set -uo pipefail
source "$ROOT/code/env.sh"
[ -f "$W/bundle/.complete" ] || { echo "no bundle view"; exit 3; }
rc=0
$GG paper --no-draw -o "$W/out" -t "$NT" --max-memory "$MEM" > "$W/logs/paper_q0.95.out" 2>&1 || rc=1
echo "$(date +%T) q0.95 done (rc $rc)"
for q in 0.90 0.99; do
  $GG paper fig5 --q $q --no-draw -o "$W/out" -t "$NT" --max-memory "$MEM" > "$W/logs/paper_q$q.out" 2>&1 || rc=1
  echo "$(date +%T) q$q done (rc $rc)"
done
tail -3 "$W"/logs/paper_q*.out
gcloud storage rsync -r "$W/out" "$GCS/$MODEL/paper" > "$W/logs/paper_upload.out" 2>&1 || rc=1
exit $rc
