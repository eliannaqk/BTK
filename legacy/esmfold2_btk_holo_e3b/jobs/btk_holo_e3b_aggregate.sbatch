#!/bin/bash -l
# Aggregate the matched BTK holo panel and expose E3-B candidates to AF3.
#SBATCH -A prio_ji225
#SBATCH -p priority
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --job-name=btk-e3b-agg

set -euo pipefail
umask 002
ROOT=${CAMPAIGN_ROOT:?CAMPAIGN_ROOT is required}
PY=/home/eqk3/ESMFold2/.venv/bin/python
OVERLAY=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b/overlay
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
"$PY" "$OVERLAY/aggregate_btk_holo_results.py" --campaign-root "$ROOT"
