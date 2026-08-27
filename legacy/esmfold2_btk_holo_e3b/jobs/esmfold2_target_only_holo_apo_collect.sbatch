#!/bin/bash -l
# Collect target-only ESMFold2 BTK holo/apo structural comparisons.
#SBATCH -A prio_ji225
#SBATCH -p priority
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --job-name=btk-esm2-target-collect

set -euo pipefail
umask 002

RUN_ROOT=${RUN_ROOT:?RUN_ROOT is required}
CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1

/home/eqk3/ESMFold2/.venv/bin/python "$CAMPAIGN_HOME/analysis/compare_esmfold2_btk_holo_apo_target_only.py" \
  --run-root "$RUN_ROOT" \
  --model-seeds 0 1 2 3 4
