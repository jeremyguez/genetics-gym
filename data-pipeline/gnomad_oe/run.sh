#!/usr/bin/env bash
# gnomAD new / old cohort observed and expected missense counts, from the gnomAD release to the
# per-variant tables (README.md). Run on the VM of vm_setup.sh; every step writes under $GNOMAD_OE_WORK.
set -euo pipefail
cd "$(dirname "$0")"
export GNOMAD_OE_WORK=${GNOMAD_OE_WORK:-/data}
export JAVA_HOME=${JAVA_HOME:-/usr/lib/jvm/temurin-11-jdk-amd64}
export PATH=$JAVA_HOME/bin:$PATH
PY=${PY:-/opt/hail/bin/python}
REL=gs://gcp-public-data--gnomad/release/4.1.1/constraint
IN=$GNOMAD_OE_WORK/inputs
GW=$GNOMAD_OE_WORK/gw
RES=$GNOMAD_OE_WORK/results
mkdir -p "$IN" "$GW" "$RES" "$GNOMAD_OE_WORK/tmp" "$GNOMAD_OE_WORK/spark"

echo "### 1. inputs"
cp model_params_v4.1.1.json "$IN/"
gcloud storage cp "$REL/model/gnomad.v4.1.1.mutation_rate.tsv" "$IN/"
gcloud storage cat "$REL/gnomad.v4.1.1.constraint_metrics.tsv.bgz" | gunzip > "$IN/gnomad.v4.1.1.constraint_metrics.tsv"
gcloud storage cat gs://missense-scoring/mutation/everything_with_uniprot.tsv.bgz | gunzip > "$IN/everything.tsv"
$PY convert_everything.py "$IN/everything.tsv" "$IN/everything_mane.parquet"
rm "$IN/everything.tsv"
$PY extract_inputs.py
$PY extract_sex_chroms.py
$PY build_sex_chroms.py
$PY extract_nonukb_v2.py
$PY extract_constraint_tables.py

echo "### 2. checks: site rules vs the v4.1.1 release, non-UKB refit vs gnomAD's non-UKB run"
$PY model_polars.py --tx-out "$RES/mis_tx_v4.1.1.tsv"
$PY prep_nonukb_inputs.py
$PY model_gnomad.py --cohort v4 --inputs "$GW/non_ukb" --params "$GW/non_ukb/model_params.json" \
    --tx-out "$RES/mis_tx_gw_non_ukb_refit.tsv" --models-out "$RES/models_gw_non_ukb_refit.tsv"
$PY validate_nonukb.py "$RES/mis_tx_gw_non_ukb_refit.tsv" "$RES/gnomad_nonukb_mis_tx.tsv" all

echo "### 3. models refitted on the new (new_v2s) and old (old_v2) cohorts"
for c in new_v2s old_v2; do
    $PY model_gnomad.py --cohort v4 --inputs "$GW/$c" --params "$GW/$c/model_params.json" \
        --sites-out "$RES/mis_sites_gw_$c.parquet" --tx-out "$RES/mis_tx_gw_$c.tsv" \
        --models-out "$RES/models_gw_$c.tsv"
done

echo "### 4. per-variant tables"
$PY export_v2_targets.py
$PY export_gnomad_new_oe.py
