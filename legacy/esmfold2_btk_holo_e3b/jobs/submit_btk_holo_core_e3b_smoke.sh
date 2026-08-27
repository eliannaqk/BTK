#!/bin/bash -l
# Submit only the approved deterministic strict-core E3-B smoke.
# A panel is intentionally not submitted by this launcher.

set -euo pipefail
umask 002

CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
CORE=/home/eqk3/generatorESMFold/oob-e1e3b-core
SCRATCH=/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch
MANIFEST_SOURCE="$CAMPAIGN_HOME/campaigns/btk_8fd9_xqq_clobe_core_e3b_sgd_smoke.json"
LOSS_SPEC="$CAMPAIGN_HOME/LOSS_SPEC_CLOBE_HOLO_CORE_DRAFT.md"
SLURM_ACCOUNT=${SLURM_ACCOUNT:-prio_ji225}
SLURM_PARTITION=${SLURM_PARTITION:-priority_gpu}
SLURM_GPU_TYPE=${SLURM_GPU_TYPE:-h200}

[[ -f "$MANIFEST_SOURCE" ]] || { echo "missing strict-core smoke manifest" >&2; exit 2; }
[[ -f "$LOSS_SPEC" ]] || { echo "missing approved strict-core loss specification" >&2; exit 2; }
git -C "$CORE" rev-parse --is-inside-work-tree >/dev/null 2>&1 || { echo "missing core checkout" >&2; exit 2; }

stamp=$(date -u +%Y%m%dT%H%M%SZ)
ROOT="$SCRATCH/outputs/btk_8fd9_xqq_clobe_core_e3b_sgd_smoke_$stamp"
mkdir -p "$ROOT/logs" "$ROOT/provenance"
cp "$MANIFEST_SOURCE" "$ROOT/campaign_manifest.json"
cp "$LOSS_SPEC" "$ROOT/provenance/"
cp "$CAMPAIGN_HOME/EPITOPE_REDISCOVERY_20A_DSASA.md" "$ROOT/provenance/"
sha256sum \
  "$ROOT/campaign_manifest.json" \
  "$CAMPAIGN_HOME/overlay/btk_holo_design.py" \
  "$CAMPAIGN_HOME/overlay/run_btk_holo_campaign.py" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_surface_worker.sbatch" \
  > "$ROOT/provenance/source_sha256.txt"
git -C "$CORE" rev-parse HEAD > "$ROOT/provenance/core_head.txt"
git -C "$CORE" status --short > "$ROOT/provenance/core_status_before_submission.txt"

smoke_job=$(sbatch --parsable --account="$SLURM_ACCOUNT" --partition="$SLURM_PARTITION" --gres="gpu:${SLURM_GPU_TYPE}:1" \
  --job-name=btk-core-e3b-smoke --time=00:45:00 \
  --output="$ROOT/logs/smoke-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT,MODE=smoke,PANEL_WORKERS=1" \
  "$CAMPAIGN_HOME/jobs/btk_holo_e3b_surface_worker.sbatch")
smoke_job=${smoke_job%%;*}

python - "$ROOT/submission.json" "$ROOT" "$smoke_job" "$SLURM_ACCOUNT" "$SLURM_PARTITION" "$SLURM_GPU_TYPE" <<'PY'
import json
import sys
from pathlib import Path

Path(sys.argv[1]).write_text(json.dumps({
    "campaign_root": sys.argv[2],
    "strict_core_e3b_smoke_job": sys.argv[3],
    "slurm_account": sys.argv[4],
    "slurm_partition": sys.argv[5],
    "slurm_gpu_type": sys.argv[6],
    "dependency_order": ["deterministic_strict_core_e3b_smoke_only"],
    "panel_submitted": False,
}, indent=2, sort_keys=True) + "\n")
PY
printf '%s\n' "$ROOT"
