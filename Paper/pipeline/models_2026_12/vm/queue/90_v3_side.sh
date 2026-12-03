#!/usr/bin/env bash
# Analyses quoted in the manuscript and its supplement that stages 30-80 do not cover (inventory for manuscript v3,
# 2 December 2026), with the scripts that produced the v2.3 values (payload/v3side):
#   note5_sites, note5_overlap, note5_rounding   Supplementary Note 6.4-6.5 (definitions of the new cohort)
#   bundle_counts                                Supplementary Note 2.3.1 (rows with an expected count)
#   calibration, population_check                Supplementary Note 8.8, Supplementary Table 11
#   cohorts_absent                               Supplementary Notes 3.3 and 8.5 (variants absent from the old cohort,
#                                                meta-analysis of the six cohorts)
#   sigtests, q99                                paired tests of Supplementary Notes 4, 8.5, 8.6 (top 5%, 10%, 1%),
#                                                balanced ClinVar re-drawn with 21 seeds
#   metrics_compare (parts 1 and 3)              Supplementary Table 10 (AUROC, AUPRC, partial AUROC)
# Everything is written to $W/v3_side and gs://.../MODEL/v3_side; nothing else is touched.
set -uo pipefail
source "$ROOT/code/env.sh"
S=$P/v3side
O=$W/v3_side
L=$O/log
mkdir -p "$L"
CUR=$W/out/current
CH=$CUR/fig5/featmodel_vsm/featmodel_vsm_scores.parquet
[ -f "$CH" ] || { echo "no CHIVES scores"; exit 3; }
rc_file=$L/failed
rm -f "$rc_file"
step() { echo "$(date +%T) $*" >> "$L/status"; }
run() {  # run NAME CMD...: one step, logged, with its exit code in the status file
  local name=$1; shift
  step "$name"
  "$@" > "$L/$name.log" 2>&1
  local r=$?
  step "$name exit $r"
  [ $r -eq 0 ] || echo "$name" >> "$rc_file"
}
export GGYM_THREADS=$(( NT / 4 )) GGYM_MAX_MEMORY=$(( ${MEM%G} / 4 ))G

if [ ! -f "$ROOT/n5/.complete" ]; then
  mkdir -p "$ROOT/n5"
  gcloud storage cp -r gs://genetics-gym-final/extra_methods/main_2026_11_af/n5_extract/nonukb \
    gs://genetics-gym-final/extra_methods/main_2026_11_af/n5_extract/v2 "$ROOT/n5/" > "$L/n5_dl.log" 2>&1 \
    && touch "$ROOT/n5/.complete"
fi

note5_chain() {
  run note5_sites $PY "$S/note5_sites.py" "$O/note5_sites"
  run note5_overlap $PY "$S/note5_overlap.py" "$CH" "$O/note5_overlap.tsv"
  run note5_rounding $PY "$S/note5_rounding.py" "$ROOT/n5" "$CH" "$O/note5_rounding"
}
calibration_chain() {
  run bundle_counts $PY "$S/bundle_counts.py" "$W/bundle" "$O/bundle_counts.json"
  run calibration $PY -u "$S/calibrate.py" "$CH" "$S/labels.parquet" "$O/calibration" --boot 1000
  run population_check $PY "$S/population_check.py" "$CH" "$S/labels.parquet" "$O/calibration"
  mkdir -p "$O/cohorts_absent"
  run cohorts_absent $PY "$S/cohorts_absent.py" "$W/bundle" "$CH" "$O/cohorts_absent"
}
sig_chain() {
  local SW=$O/sig_work QW=$O/q99_work
  rm -rf "$SW" "$QW"
  mkdir -p "$SW/supp" "$SW/results" "$QW/results"
  ln -s "$CUR" "$SW/paper"
  ln -s "$ROOT/extra7" "$SW/extra7"
  for s in CHIVES_supp CHIVES_supp_noAF; do
    cp "$W/extra/$s/${s}_scores.parquet" "$SW/supp/"
    cp "$W/extra/$s/${s}_scores.yaml" "$SW/supp/" 2> /dev/null
  done
  cp "$W/tests/note7_cohorts/results.tsv" "$SW/results/note7.tsv"
  cp "$W/out/current-top10/fig5/evaluation/results.tsv" "$SW/results/fig5_top10.tsv"
  cp "$W/extra/fig5_extra_evaluation/results.tsv" "$SW/results/extra.tsv"
  run sigtests $PY "$S/sigtests.py" "$SW" "$O/sigtests"
  ln -s "$CUR" "$QW/paper"
  run note7_q99 $PY "$S/note7_q99.py" "$CUR" "$O/note7_q99"
  cp "$O/note7_q99/results.tsv" "$QW/results/note7_q99.tsv"
  cp "$W/out/current-top1/fig5/evaluation/results.tsv" "$QW/results/fig5_top1.tsv"
  run sigtests_q99 $PY "$S/sigtests_q99.py" "$QW" "$O/sigtests_q99"
  step "test_chives_q0.99"
  GGYM_Q=0.99 $PY "$P/tests/test_chives.py" "$CUR" > "$O/test_chives_q0.99.txt" 2>&1
  step "test_chives_q0.99 exit $?"
}
metrics_chain() {
  PARTS=1,3 WORKERS=50 run metrics_compare $PY "$S/metrics_compare.py" "$CUR" "$O/metrics_compare"
  run metrics_summary $PY "$S/summarize.py" "$O/metrics_compare"
}

note5_chain &
calibration_chain &
sig_chain &
metrics_chain &
wait
rm -rf "$O/sig_work" "$O/q99_work"
gcloud storage rsync -r -x '.*_scores\.parquet$' "$O" "$GCS/$MODEL/v3_side" > "$L/upload.log" 2>&1
cat "$L/status"
[ -f "$rc_file" ] && { echo "failed: $(tr '\n' ' ' < "$rc_file")"; exit 1; }
exit 0
