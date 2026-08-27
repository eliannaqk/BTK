#!/bin/bash -l
# Official AF3 H200 inference for one cached BTK confirmation task.
#SBATCH -A prio_ji225
#SBATCH -p priority_gpu
#SBATCH --gres=gpu:h200:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --job-name=btk-af3-infer

set -euo pipefail
umask 002
MANIFEST=${AF3_TASK_MANIFEST:?AF3_TASK_MANIFEST is required}
INDEX=${SLURM_ARRAY_TASK_ID:?array index is required}
source /home/eqk3/.hpc_env.sh
use_env /home/eqk3/project_pi_mg269/eqk3/.conda-envs/oc-af3
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

read -r JOB CACHE OUTROOT < <(python - "$MANIFEST" "$INDEX" <<'PY'
import csv, sys
from pathlib import Path
with open(sys.argv[1], newline='') as handle:
    rows=list(csv.DictReader(handle, delimiter='\t'))
row=rows[int(sys.argv[2])]
print(row['job_name'], row['cache_json_path'], str(Path(row['cache_json_path']).parents[1]))
PY
)
[[ -f "$CACHE" ]] || { echo "missing staged AF3 cache: $CACHE" >&2; exit 1; }
mkdir -p "$OUTROOT/output" "$OUTROOT/tmp/${SLURM_JOB_ID}_${INDEX}"
export TMPDIR="$OUTROOT/tmp/${SLURM_JOB_ID}_${INDEX}"
cd /home/eqk3/MDK_mber/mber-open/af3_workspace/alphafold3_src
python run_alphafold.py \
  --json_path="$CACHE" \
  --model_dir=/home/eqk3/project_pi_mg269/eqk3/alphafold3 \
  --output_dir="$OUTROOT/output" \
  --run_data_pipeline=false \
  --run_inference=true \
  --db_dir=/home/eqk3/project_pi_mg269/eqk3/public_databases
