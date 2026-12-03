#!/usr/bin/env bash
# Bootstrap of genes for the comparisons of two correlations across methods (2 December 2026, manuscript v3):
#   decompose_boot   Fig. 3a,b and Extended Data Fig. 5c (nine established datasets), per gene and per variant
#   partition_boot   Fig. 4b (gnomAD depletion, between-gene only versus within-gene only)
# All processes run side by side. Everything is written to $W/gene_boot and gs://.../MODEL/gene_boot.
set -uo pipefail
source "$ROOT/code/env.sh"
S=$P/geneboot
O=$W/gene_boot
L=$O/log
mkdir -p "$L" "$O/decompose" "$O/partition"
export GGYM_THREADS=10 GGYM_MAX_MEMORY=40G POLARS_MAX_THREADS=10 OMP_NUM_THREADS=10 OPENBLAS_NUM_THREADS=10
$PY -u "$S/partition_boot.py" --data "$W/bundle" --check "$W/out/current/fig4/partition/depletion_partition.tsv" \
  --n-boot 10000 -o "$O/partition" > "$L/partition.log" 2>&1 &
for d in dd asd chd asc schema epi25 clinvar genebass fine_mapped; do
  for u in gene variant; do
    n=10000
    [ "$u" = variant ] && n=1000
    $PY -u "$S/decompose_boot.py" --data "$W/bundle" --dataset $d --unit $u --n-boot $n -o "$O/decompose" \
      > "$L/decompose_${d}_$u.log" 2>&1 &
  done
done
rc=0
for j in $(jobs -p); do wait "$j" || rc=1; done
tail -n 3 "$L"/*.log
gcloud storage rsync -r "$O" "$GCS/$MODEL/gene_boot" > "$L/upload.out" 2>&1 || rc=1
exit $rc
