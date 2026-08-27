#!/bin/bash -l
# Submit the BTK+XQQ E3-B campaign with its deterministic and AF3 gates.

set -euo pipefail
umask 002

CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
CORE=/home/eqk3/generatorESMFold/oob-e1e3b-core
SCRATCH=/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch
MANIFEST_SOURCE="$CAMPAIGN_HOME/campaigns/btk_8fd9_xqq_clobe_e3b_sgd_15seed.json"
[[ -f "$MANIFEST_SOURCE" ]] || { echo "missing campaign manifest: $MANIFEST_SOURCE" >&2; exit 2; }
git -C "$CORE" rev-parse --is-inside-work-tree >/dev/null 2>&1 \
  || { echo "missing core checkout: $CORE" >&2; exit 2; }

stamp=$(date -u +%Y%m%dT%H%M%SZ)
ROOT="$SCRATCH/outputs/btk_8fd9_xqq_clobe_e3b_sgd_$stamp"
mkdir -p "$ROOT/logs" "$ROOT/provenance"
cp "$MANIFEST_SOURCE" "$ROOT/campaign_manifest.json"
sha256sum "$ROOT/campaign_manifest.json" \
  "$CAMPAIGN_HOME/overlay/btk_holo_design.py" \
  "$CAMPAIGN_HOME/overlay/run_btk_holo_campaign.py" \
  "$CAMPAIGN_HOME/overlay/aggregate_btk_holo_results.py" \
  > "$ROOT/provenance/source_sha256.txt"
git -C "$CORE" rev-parse HEAD > "$ROOT/provenance/core_head.txt"
git -C "$CORE" status --short > "$ROOT/provenance/core_status_before_submission.txt"

smoke_job=$(sbatch --parsable \
  --output="$ROOT/logs/smoke-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT,MODE=smoke,PANEL_WORKERS=1" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_worker.sbatch")
smoke_job=${smoke_job%%;*}
panel_job=$(sbatch --parsable --dependency="afterok:$smoke_job" --array=0-2 \
  --output="$ROOT/logs/panel-%A_%a.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT,MODE=panel,PANEL_WORKERS=3" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_worker.sbatch")
panel_job=${panel_job%%;*}
aggregate_job=$(sbatch --parsable --dependency="afterok:$panel_job" \
  --output="$ROOT/logs/aggregate-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_aggregate.sbatch")
aggregate_job=${aggregate_job%%;*}
af3_stage_job=$(sbatch --parsable --dependency="afterok:$aggregate_job" \
  --output="$ROOT/logs/af3-stage-holo-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT" \
  "$CAMPAIGN_HOME/jobs/af3_stage_holo_and_submit.sbatch")
af3_stage_job=${af3_stage_job%%;*}

python - "$ROOT/submission.json" "$ROOT" "$smoke_job" "$panel_job" "$aggregate_job" "$af3_stage_job" <<'PY'
import json
import sys
from pathlib import Path
Path(sys.argv[1]).write_text(json.dumps({
    "campaign_root": sys.argv[2],
    "smoke_job": sys.argv[3],
    "panel_array_job": sys.argv[4],
    "aggregate_job": sys.argv[5],
    "af3_holo_staging_job": sys.argv[6],
    "dependency_order": ["smoke", "matched_oob_e3b_panel", "aggregate", "holo_af3_stage", "holo_af3", "apo_af3_if_holo_passes"],
}, indent=2, sort_keys=True) + "\n")
PY
printf '%s\n' "$ROOT"
