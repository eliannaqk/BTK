#!/bin/bash -l
# Matched target-only BTK+XQQ and BTK-apo ESMFold2 state readout.
#SBATCH -A prio_ji225
#SBATCH -p priority_gpu
#SBATCH --gres=gpu:h200:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --job-name=btk-esm2-target

set -euo pipefail
umask 002

RUN_ROOT=${RUN_ROOT:?RUN_ROOT is required}
MODEL_SEED=${SLURM_ARRAY_TASK_ID:?submit model seeds 0-4}
CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
REPO=/home/eqk3/ESMFold2
SCRATCH=/home/eqk3/project_pi_mg269/eqk3/esmfold2_scratch

export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1} TOKENIZERS_PARALLELISM=false
export PYTORCH_ALLOC_CONF=expandable_segments:True
export HF_HOME=$SCRATCH/hf_cache HF_HUB_CACHE=$SCRATCH/hf_cache/hub TMPDIR=$SCRATCH/tmp
mkdir -p "$RUN_ROOT/seed_$MODEL_SEED" "$HF_HOME" "$HF_HUB_CACHE" "$TMPDIR"

echo "[run_root] $RUN_ROOT"
echo "[model_seed] $MODEL_SEED"
echo "[node] $(hostname)"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader

"$REPO/.venv/bin/python" "$REPO/scripts/run_esmfold2_from_af3_manifest.py" \
  --manifest "$CAMPAIGN_HOME/analysis/btk_esmfold2_holo_apo_target_only_manifest.json" \
  --out-dir "$RUN_ROOT/seed_$MODEL_SEED" \
  --per-target-output-root "$RUN_ROOT/seed_$MODEL_SEED/targets" \
  --model-repo biohub/ESMFold2 \
  --num-loops 20 \
  --num-sampling-steps 100 \
  --num-diffusion-samples 5 \
  --sample-selection ptm \
  --seed "$MODEL_SEED" \
  --esmc-precision bf16 \
  --chunk-size 64
