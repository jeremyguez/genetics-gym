#!/usr/bin/env bash
# Fig. 5d-f, Extended Data Fig. 10: correlations between the methods, CHIVES and the residue features (corr_all.py);
# CHIVES refitted without each colour group (logo), without the ClinVar-trained methods (logo_clinvar) and without
# each method or residue feature (lomo_all), tested against CHIVES (logo_eval.py); gnomAD depletion of the
# leave-one-out models at the top 10%, 5% and 1% (lomo_all_q.py).
set -uo pipefail
source "$ROOT/code/env.sh"
R=$P/redundancy
F5=$W/out/current/fig5
O=$W/redundancy
L=$W/logs
CH=$F5/featmodel_vsm/featmodel_vsm_scores.parquet
[ -f "$CH" ] || { echo "no CHIVES scores"; exit 3; }
mkdir -p "$O"
GB=$(( $(free -g | awk '/Mem:/ {print $2}') * 85 / 100 ))
rc=0

# Finished parts are kept when the stage is run again. A step that fails is tried once more: the loader of the
# method columns has a rare race between its threads ("dictionary keys changed during iteration").
twice() { "$@" || { echo "$(date +%T) failed, second try: ${*: -3}"; "$@"; }; }

[ -f "$O/corr_all/spearman_all_wg.tsv" ] || GGYM_THREADS=$NT GGYM_MAX_MEMORY=$MEM \
  twice $PY "$R/corr_all.py" "$CH" "$O/corr_all" > "$L/corr_all.out" 2>&1 || rc=1
echo "$(date +%T) corr_all (rc $rc)"

# train NAME=GROUPS_JSON ...: the models of the given sets side by side
train() {
  local n=0 spec name k t pids=()
  for spec in "$@"; do
    n=$(( n + $($PY -c "import json; print(len(json.load(open('$R/${spec#*=}'))['groups']))") ))
  done
  t=$(( NT / n ))
  for spec in "$@"; do
    name=${spec%%=*}
    mkdir -p "$L/$name"
    for k in $(seq 1 "$($PY -c "import json; print(len(json.load(open('$R/${spec#*=}'))['groups']))")"); do
      GGYM_THREADS=$t OMP_NUM_THREADS=$t GGYM_MAX_MEMORY=$(( GB / n ))G \
        $PY "$R/logo_eval.py" "$R/${spec#*=}" "$F5" "$O/$name" train "$k" > "$L/$name/train$k.out" 2>&1 &
      pids+=($!)
    done
  done
  wait "${pids[@]}"
  for spec in "$@"; do
    name=${spec%%=*}
    k=$(grep -L '^done' "$L/$name"/train*.out | wc -l)
    echo "$(date +%T) $name trained, $k failed ($n models side by side, $t threads each)"
    for f in $(grep -L '^done' "$L/$name"/train*.out); do
      k=$(basename "$f" .out); k=${k#train}
      mv "$f" "$f.failed"
      GGYM_THREADS=$NT GGYM_MAX_MEMORY=$MEM $PY "$R/logo_eval.py" "$R/${spec#*=}" "$F5" "$O/$name" train "$k" \
        > "$f" 2>&1
      grep -q '^done' "$f" || rc=1
      echo "$(date +%T) $name model $k trained again (rc $rc)"
    done
  done
}
train logo=groups_colours.json logo_clinvar=groups_clinvar.json
train lomo_all=groups_lomo.json

for spec in logo=groups_colours.json logo_clinvar=groups_clinvar.json lomo_all=groups_lomo.json; do
  name=${spec%%=*}
  [ -f "$O/$name/tests.tsv" ] || GGYM_THREADS=$NT GGYM_MAX_MEMORY=$MEM \
    twice $PY "$R/logo_eval.py" "$R/${spec#*=}" "$F5" "$O/$name" evaluate > "$L/$name/evaluate.out" 2>&1 || rc=1
  echo "$(date +%T) $name evaluated (rc $rc)"
done

# depletion at the three cutoffs: CHIVES and the 25 leave-one-out models, in 5 processes
mkdir -p "$O/q_out"
pids=()
for c in 0 1 2 3 4; do
  specs=()
  [ $c -eq 0 ] && specs+=("featmodel_vsm=$CH")
  for k in $(seq 1 25); do
    f=$O/lomo_all/logo$k/logo${k}_scores.parquet
    [ $(( k % 5 )) -eq $c ] || continue
    # a missing file is never passed on: lomo_all_q.py would fetch the manuscript's scores instead
    if [ -f "$f" ]; then specs+=("logo$k=$f"); else echo "logo$k: no scores"; rc=1; fi
  done
  [ -f "$O/q_out/part$c.tsv" ] && [ "$(wc -l < "$O/q_out/part$c.tsv")" = $(( 6 * ${#specs[@]} + 1 )) ] && continue
  GGYM_THREADS=$(( NT / 5 )) GGYM_MAX_MEMORY=$(( GB / 5 ))G twice $PY "$R/lomo_all_q.py" "$O/q_out/part$c.tsv" \
    "${specs[@]}" > "$L/lomo_all_q_$c.out" 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || rc=1; done
{ head -1 "$O/q_out/part0.tsv"; for c in 0 1 2 3 4; do tail -n +2 "$O/q_out/part$c.tsv"; done; } > "$O/lomo_all_q.tsv"
echo "$(date +%T) lomo_all_q: $(( $(wc -l < "$O/lomo_all_q.tsv") - 1 )) rows, 156 expected (rc $rc)"

# the scores of the refitted models stay on the machine
gcloud storage rsync -r -x '.*_scores\.parquet$' "$O" "$GCS/$MODEL/redundancy" > "$L/redundancy_upload.out" 2>&1 || rc=1
exit $rc
