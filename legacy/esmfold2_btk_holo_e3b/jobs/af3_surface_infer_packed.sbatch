#!/bin/bash -l
# Official AF3 H200 inference from cached data JSONs, packed per GPU shard.
#SBATCH -A prio_ji225
#SBATCH -p priority_gpu
#SBATCH --gres=gpu:h200:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --job-name=btk-af3-surface

set -euo pipefail
umask 002

MANIFEST=${AF3_TASK_MANIFEST:?AF3_TASK_MANIFEST is required}
AF3_ROOT=${AF3_ROOT:?AF3_ROOT is required}
SHARD_COUNT=${AF3_SHARD_COUNT:?AF3_SHARD_COUNT is required}
SHARD_INDEX=${SLURM_ARRAY_TASK_ID:?array index is required}
[[ "$SHARD_INDEX" -ge 0 && "$SHARD_INDEX" -lt "$SHARD_COUNT" ]] || { echo "invalid AF3 shard index" >&2; exit 2; }

source /home/eqk3/.hpc_env.sh
use_env /home/eqk3/project_pi_mg269/eqk3/.conda-envs/oc-af3
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export PYTHONDONTWRITEBYTECODE=1

SHARD_INPUT="$AF3_ROOT/infer_input_shards/${SLURM_JOB_ID}_shard_${SHARD_INDEX}"
mkdir -p "$SHARD_INPUT" "$AF3_ROOT/output" "$AF3_ROOT/tmp/${SLURM_JOB_ID}_${SHARD_INDEX}"
export TMPDIR="$AF3_ROOT/tmp/${SLURM_JOB_ID}_${SHARD_INDEX}"

python - "$MANIFEST" "$SHARD_INDEX" "$SHARD_COUNT" "$SHARD_INPUT" <<'PY'
import csv
import os
import sys
from pathlib import Path

manifest, shard_index, shard_count, destination = sys.argv[1:]
shard_index, shard_count = int(shard_index), int(shard_count)
destination_path = Path(destination)
with Path(manifest).open(newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))
assigned = 0
for index, row in enumerate(rows):
    if index % shard_count != shard_index:
        continue
    source = Path(row["cache_json_path"])
    if not source.is_file():
        raise SystemExit(f"missing AF3 cache for task {index}: {source}")
    link = destination_path / source.name
    os.symlink(source, link)
    assigned += 1
if assigned == 0:
    raise SystemExit(f"AF3 shard {shard_index} has no assigned tasks")
print(f"AF3 shard {shard_index}: {assigned} cached inputs")
PY

cd /home/eqk3/MDK_mber/mber-open/af3_workspace/alphafold3_src
python run_alphafold.py \
  --input_dir="$SHARD_INPUT" \
  --model_dir=/home/eqk3/project_pi_mg269/eqk3/alphafold3 \
  --output_dir="$AF3_ROOT/output" \
  --run_data_pipeline=false \
  --run_inference=true \
  --db_dir=/home/eqk3/project_pi_mg269/eqk3/public_databases
