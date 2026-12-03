#!/usr/bin/env bash
# De novo observed / expected of the manuscript (Extended Data Figs 3d,e and 4b,d, Supplementary Fig. 4j,k): the
# mutation-rate expected counts of reorg_check/scripts/build_denovo_oe.py, without (mu, the manuscript) and with
# the ridge regional rate (mu_ridge). They do not depend on the gnomAD model: run once, with sat_ridge, and written
# to $GCS/denovo_oe.
set -uo pipefail
source "$ROOT/code/env.sh"
[ "$MODEL" = sat_ridge ] || { echo "the same for every model: run with sat_ridge only"; exit 0; }
D=$ROOT/denovo_oe
L=$W/logs
mkdir -p "$D/inputs"
gcloud storage cp "$GCS/inputs/mis_sites_v4.1.1.parquet" \
  gs://genetics-gym-final/gnomad_oe/mu_calibration_2026-11-30/regional/bundle_exp/rr_positions.parquet "$D/inputs/" \
  > "$L/denovo_dl.out" 2>&1 || exit 3
export GGYM_THREADS=$NT GGYM_MAX_MEMORY=$MEM
rc=0
$PY "$P/denovo/build_denovo_oe_rr.py" "$D/inputs/mis_sites_v4.1.1.parquet" "$W/bundle/core/benchmarks.parquet" \
  "$D/inputs/rr_positions.parquet" "$D/counts" > "$D/build.log" 2>&1 || rc=1
cat "$D/build.log"
for v in mu mu_ridge; do
  C=$D/counts/$v
  $PY - > "$D/bench_$v.log" 2>&1 <<PYEOF || rc=1
import geneticsgym as gg
gg.bench("all", datasets="$C/dd_oe_mu.parquet,$C/asd_oe_mu.parquet,$C/chd_oe_mu.parquet",
         metrics="oe@0.95,oe_wg@0.95", vs="none", merge="outer", out="$D/$v/bench", figures=False, n_boot=200)
PYEOF
  echo "$(date +%T) $v bench (rc $rc)"
  $PY "$P/denovo/oe_gene_boot.py" "$C" "$D/$v/oe_gene_boot_dd.tsv" > "$D/oe_gene_boot_$v.log" 2>&1 || rc=1
  echo "$(date +%T) $v gene bootstrap (rc $rc)"
  $PY "$P/denovo/h2h_denovo_oe.py" "$C" "$D/$v/h2h_mu_pairs.tsv" > "$D/h2h_$v.log" 2>&1 || rc=1
  echo "$(date +%T) $v head to head (rc $rc)"
done
gcloud storage rsync -r -x 'inputs/.*|counts/.*' "$D" "$GCS/denovo_oe" > "$L/denovo_upload.out" 2>&1 || rc=1
exit $rc
