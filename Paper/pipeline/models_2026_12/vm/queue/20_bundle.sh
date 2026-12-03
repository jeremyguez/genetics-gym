#!/usr/bin/env bash
# Data 2026.12.1 from GCS (once per machine), then the model's view of it in $W/bundle (make_view.py).
set -euo pipefail
source "$ROOT/code/env.sh"
B=$ROOT/ggym_data/2026.12.1
if [ ! -f "$B/.complete" ]; then
  mkdir -p "$ROOT/ggym_data"
  gcloud storage cp -r gs://genetics-gym-final/ggym_data/2026.12.1 "$ROOT/ggym_data/" > "$W/logs/bundle_dl.out" 2>&1
  touch "$B/.complete"
fi
[ -f "$W/bundle/.complete" ] || $PY "$P/make_view.py" "$B" "$W/bundle" "$MODEL" "$SUFFIX" "$DENOVO"
touch "$W/bundle/.complete"
gcloud storage cp "$W/bundle/view.json" "$W/bundle/view_checks.tsv" "$GCS/$MODEL/bundle_view/" > /dev/null 2>&1
