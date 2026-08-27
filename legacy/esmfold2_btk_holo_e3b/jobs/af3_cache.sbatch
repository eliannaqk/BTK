#!/bin/bash -l
# Official AF3 CPU data-pipeline cache for one staged BTK confirmation task.
#SBATCH -A prio_ji225
#SBATCH -p priority
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --job-name=btk-af3-cache

set -euo pipefail
umask 002
MANIFEST=${AF3_TASK_MANIFEST:?AF3_TASK_MANIFEST is required}
INDEX=${SLURM_ARRAY_TASK_ID:?array index is required}
source /home/eqk3/.hpc_env.sh
use_env /home/eqk3/project_pi_mg269/eqk3/.conda-envs/oc-af3
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

read -r JOB JSON CACHE OUTROOT < <(python - "$MANIFEST" "$INDEX" <<'PY'
import csv, sys
with open(sys.argv[1], newline='') as handle:
    rows=list(csv.DictReader(handle, delimiter='\t'))
row=rows[int(sys.argv[2])]
print(row['job_name'], row['json_path'], row['cache_json_path'], str(__import__('pathlib').Path(row['cache_json_path']).parents[1]))
PY
)
mkdir -p "$(dirname "$CACHE")" "$OUTROOT/cache_raw" "$OUTROOT/tmp/${SLURM_JOB_ID}_${INDEX}"
export TMPDIR="$OUTROOT/tmp/${SLURM_JOB_ID}_${INDEX}"
cd /home/eqk3/MDK_mber/mber-open/af3_workspace/alphafold3_src
python run_alphafold.py \
  --json_path="$JSON" \
  --model_dir=/home/eqk3/project_pi_mg269/eqk3/alphafold3 \
  --output_dir="$OUTROOT/cache_raw" \
  --run_data_pipeline=true \
  --run_inference=false \
  --db_dir=/home/eqk3/project_pi_mg269/eqk3/public_databases
DATA_JSON="$OUTROOT/cache_raw/$JOB/${JOB}_data.json"
[[ -f "$DATA_JSON" ]] || { echo "missing AF3 cache: $DATA_JSON" >&2; exit 1; }
cp "$DATA_JSON" "$CACHE"
