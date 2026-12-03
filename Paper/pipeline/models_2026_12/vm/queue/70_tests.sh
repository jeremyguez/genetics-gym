#!/usr/bin/env bash
# Paired tests quoted in the text: CHIVES against AlphaMissense and popEVE on gnomAD depletion (chives_vs_best.py),
# every pair of Fig. 5 (all_pairs.py), CHIVES against CPT and the best other method on balanced ClinVar at the top
# 5% and 10% (test_chives.py), the cohorts of Supplementary Note 7.5 (note7_cohorts.py, other_cohorts.py).
set -uo pipefail
source "$ROOT/code/env.sh"
T=$P/tests
F5=$W/out/current/fig5
O=$W/tests
L=$W/logs
mkdir -p "$O"
export GGYM_THREADS=$NT GGYM_MAX_MEMORY=$MEM
rc=0
# first and alone: it writes the alignment caches of the Fig. 5 models that the others read
$PY "$T/chives_vs_best.py" "$F5" "$O/chives_vs_best.tsv" > "$L/chives_vs_best.out" 2>&1 || rc=1
echo "$(date +%T) chives_vs_best (rc $rc)"
export GGYM_THREADS=$(( NT / 3 )) GGYM_MAX_MEMORY=$(( ${MEM%G} / 3 ))G
$PY "$T/all_pairs.py" "$F5" "$O/all_pairs.tsv" > "$L/all_pairs.out" 2>&1 &
p1=$!
( r=0
  for q in 0.95 0.90; do
    GGYM_Q=$q $PY "$T/test_chives.py" "$W/out/current" > "$O/test_chives_q$q.txt" 2>&1 || r=1
  done
  exit $r ) &
p2=$!
( r=0
  $PY "$P/side/note7_cohorts.py" "$W/out/current" "$O/note7_cohorts" > "$L/note7_cohorts.out" 2>&1 || r=1
  $PY "$T/other_cohorts.py" "$W/out/current" "$O/other_cohorts" > "$L/other_cohorts.out" 2>&1 || r=1
  exit $r ) &
p3=$!
wait $p1 || rc=1; echo "$(date +%T) all_pairs (rc $rc)"
wait $p2 || rc=1; echo "$(date +%T) test_chives (rc $rc)"
wait $p3 || rc=1; echo "$(date +%T) note 7 cohorts (rc $rc)"
gcloud storage rsync -r "$O" "$GCS/$MODEL/tests" > "$L/tests_upload.out" 2>&1 || rc=1
exit $rc
