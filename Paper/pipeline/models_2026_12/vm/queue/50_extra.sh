#!/usr/bin/env bash
# Supplementary Fig. 6: the seven additional clinically trained predictors, CHIVES-supp and CHIVES-supp-noAF
# (extra18.py), with the Fig. 5 models of this run.
set -uo pipefail
source "$ROOT/code/env.sh"
E=$ROOT/extra7
L=$W/logs
if [ ! -f "$E/.complete" ]; then
  mkdir -p "$E"
  for n in VEST4 BayesDel_noAF BayesDel_addAF ClinPred MetaRNN VARITY_R VARITY_R_LOO; do
    gcloud storage cp "gs://genetics-gym-final/extra_methods/scores/$n.parquet" \
      "gs://genetics-gym-final/extra_methods/scores/$n.yaml" "$E/" || exit 3
  done > "$L/extra_dl.out" 2>&1
  touch "$E/.complete"
fi
export GGYM_THREADS=$NT GGYM_MAX_MEMORY=$MEM
rc=0
$PY "$P/side/extra18.py" train "$E" "$W/extra" > "$L/extra_train.out" 2>&1 || rc=1
echo "$(date +%T) train (rc $rc)"
$PY "$P/side/extra18.py" evaluate "$E" "$W/extra" "$W/out/current" > "$L/extra_evaluate.out" 2>&1 || rc=1
echo "$(date +%T) evaluate (rc $rc)"
tail -2 "$L/extra_train.out" "$L/extra_evaluate.out"
gcloud storage rsync -r -x '.*_scores\.parquet$' "$W/extra" "$GCS/$MODEL/extra" > "$L/extra_upload.out" 2>&1 || rc=1
exit $rc
