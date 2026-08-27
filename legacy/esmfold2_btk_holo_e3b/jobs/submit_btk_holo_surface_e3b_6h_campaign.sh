#!/bin/bash -l
# Submit the approved six-hour BTK+XQQ holo-surface E3-B campaign.

set -euo pipefail
umask 002

CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
CORE=/home/eqk3/generatorESMFold/oob-e1e3b-core
SCRATCH=/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch
MANIFEST_SOURCE="$CAMPAIGN_HOME/campaigns/btk_8fd9_xqq_clobe_surface_e3b_sgd_58seed_6h.json"
[[ -f "$MANIFEST_SOURCE" ]] || { echo "missing campaign manifest: $MANIFEST_SOURCE" >&2; exit 2; }
git -C "$CORE" rev-parse --is-inside-work-tree >/dev/null 2>&1 \
  || { echo "missing core checkout: $CORE" >&2; exit 2; }

stamp=$(date -u +%Y%m%dT%H%M%SZ)
ROOT="$SCRATCH/outputs/btk_8fd9_xqq_clobe_surface_e3b_sgd_6h_$stamp"
mkdir -p "$ROOT/logs" "$ROOT/provenance"
cp "$MANIFEST_SOURCE" "$ROOT/campaign_manifest.json"
cp "$CAMPAIGN_HOME/LOSS_SPEC_CLOBE_HOLO_SURFACE_APPROVED.md" "$ROOT/provenance/"
cp "$CAMPAIGN_HOME/EPITOPE_SURFACE_EXPANSION.md" "$ROOT/provenance/"
sha256sum \
  "$ROOT/campaign_manifest.json" \
  "$CAMPAIGN_HOME/overlay/btk_holo_design.py" \
  "$CAMPAIGN_HOME/overlay/run_btk_holo_campaign.py" \
  "$CAMPAIGN_HOME/overlay/aggregate_btk_holo_results.py" \
  "$CAMPAIGN_HOME/overlay/select_holo_confirmed.py" \
  "$CAMPAIGN_HOME/overlay/compute_btk_vhh_ligand_selectivity.py" \
  "$CAMPAIGN_HOME/overlay/stage_af3_tasks.py" \
  > "$ROOT/provenance/source_sha256.txt"
git -C "$CORE" rev-parse HEAD > "$ROOT/provenance/core_head.txt"
git -C "$CORE" status --short > "$ROOT/provenance/core_status_before_submission.txt"

smoke_job=$(sbatch --parsable --time=00:45:00 \
  --output="$ROOT/logs/smoke-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT,MODE=smoke,PANEL_WORKERS=1" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_surface_worker.sbatch")
smoke_job=${smoke_job%%;*}
panel_job=$(sbatch --parsable --dependency="afterok:$smoke_job" --time=06:00:00 \
  --output="$ROOT/logs/panel-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT,MODE=panel,PANEL_WORKERS=1" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_surface_worker.sbatch")
panel_job=${panel_job%%;*}
aggregate_job=$(sbatch --parsable --dependency="afterok:$panel_job" \
  --output="$ROOT/logs/aggregate-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_aggregate.sbatch")
aggregate_job=${aggregate_job%%;*}
af3_stage_job=$(sbatch --parsable --dependency="afterok:$aggregate_job" \
  --output="$ROOT/logs/af3-stage-holo-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT" \
  "$CAMPAIGN_HOME/jobs/af3_surface_stage_holo_and_submit.sbatch")
af3_stage_job=${af3_stage_job%%;*}

python - "$ROOT/submission.json" "$ROOT" "$smoke_job" "$panel_job" "$aggregate_job" "$af3_stage_job" <<'PY'
import json
import sys
from pathlib import Path
Path(sys.argv[1]).write_text(json.dumps({
    "campaign_root": sys.argv[2],
    "smoke_job": sys.argv[3],
    "six_hour_e3b_panel_job": sys.argv[4],
    "aggregate_job": sys.argv[5],
    "af3_holo_staging_job": sys.argv[6],
    "dependency_order": ["deterministic_e3b_smoke", "six_hour_e3b_panel", "aggregate", "generator_proxy_strictly_above_0.80_to_holo_af3", "native_holo_af3_strictly_above_0.80_to_apo_af3"],
}, indent=2, sort_keys=True) + "\n")
PY
printf '%s\n' "$ROOT"
