#!/bin/bash -l
# One H200 worker for the approved six-hour BTK holo surface E3-B arm.
# The shared generator core is only imported; it is never modified.
#SBATCH -A prio_ji225
#SBATCH -p priority_gpu
#SBATCH --gres=gpu:h200:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --job-name=btk-surface-e3b

set -euo pipefail
umask 002

ROOT=${CAMPAIGN_ROOT:?CAMPAIGN_ROOT is required}
MODE=${MODE:?MODE is required}
PANEL_WORKERS=${PANEL_WORKERS:-1}
CORE=/home/eqk3/generatorESMFold/oob-e1e3b-core
OVERLAY=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b/overlay
PY=/home/eqk3/ESMFold2/.venv/bin/python
SCRATCH=/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch

[[ -x "$PY" ]] || { echo "missing ESMFold2 runtime: $PY" >&2; exit 2; }
[[ -f "$ROOT/campaign_manifest.json" ]] || { echo "missing campaign manifest" >&2; exit 2; }

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
export TOKENIZERS_PARALLELISM=false PYTORCH_ALLOC_CONF=expandable_segments:True
export PYTHONHASHSEED=0 CUBLAS_WORKSPACE_CONFIG=:4096:8 NVIDIA_TF32_OVERRIDE=0
export HF_HOME=${SCRATCH}/hf_cache HF_HUB_CACHE=${SCRATCH}/hf_cache/hub TMPDIR=${SCRATCH}/tmp
export PYTHONPATH=${OVERLAY}:${CORE}
mkdir -p "$HF_HOME" "$HF_HUB_CACHE" "$TMPDIR" "$ROOT/logs"

if [[ "$MODE" == "smoke" ]]; then
  SHARD_INDEX=0
  PANEL_WORKERS=1
elif [[ "$MODE" == "panel" ]]; then
  SHARD_INDEX=${SLURM_ARRAY_TASK_ID:-0}
else
  echo "unknown MODE: $MODE" >&2
  exit 2
fi

"$PY" "$OVERLAY/run_btk_holo_campaign.py" \
  --manifest "$ROOT/campaign_manifest.json" \
  --output-root "$ROOT" \
  --mode "$MODE" \
  --shard-index "$SHARD_INDEX" \
  --shard-count "$PANEL_WORKERS"
