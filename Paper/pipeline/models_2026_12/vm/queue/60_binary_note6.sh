#!/usr/bin/env bash
# Supplementary Fig. 12: binary gnomAD benchmark on the whole genome versus depletion (compute_genome.py).
# Supplementary Fig. 14 (Note 6): per-gene correlations and top-5% counts (c1_main_corr.py), axes and performance
# along them (c2_note6.py); run in a copy of the scripts, which write next to themselves.
set -uo pipefail
source "$ROOT/code/env.sh"
L=$W/logs
rc=0
$PY "$P/side/compute_genome.py" "$W/bundle" "$W/binary_bvd/genome.tsv" > "$L/binary_bvd.out" 2>&1 || rc=1
echo "$(date +%T) binary versus depletion (rc $rc)"
gcloud storage rsync -r "$W/binary_bvd" "$GCS/$MODEL/binary_bvd" > "$L/binary_bvd_upload.out" 2>&1 || rc=1

N=$W/note6
mkdir -p "$N"
cp -r "$P/note6/analyses" "$N/"
tar xzf "$P/note6/note6_dropbox.tgz" -C "$N"
cd "$N/analyses"
GGYM_BUNDLE=$W/bundle C1_WORKERS=23 FIG4_TRACKING=$W/out/current/fig4/features/tracking.tsv \
  GGYM_SRC=$ROOT/genetics-gym/src $PY c1_main_corr.py > "$L/note6_c1.out" 2>&1 || rc=1
echo "$(date +%T) note 6 c1 (rc $rc)"
GGYM_BUNDLE=$W/bundle $PY c2_note6.py > "$L/note6_c2.out" 2>&1 || rc=1
echo "$(date +%T) note 6 c2 (rc $rc)"
gcloud storage rsync -r "$N/analyses/results" "$GCS/$MODEL/note6" > "$L/note6_upload.out" 2>&1 || rc=1
exit $rc
