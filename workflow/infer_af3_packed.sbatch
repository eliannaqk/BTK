#!/bin/bash -l
#SBATCH -J btk-af3-infer
#SBATCH -A pi_mg269
#SBATCH -p gpu_h200
#SBATCH --gres=gpu:h200:1
#SBATCH --array=0-2
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH -o slurm-%A_%a.out

set -euo pipefail
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
source /home/eqk3/.hpc_env.sh
conda activate oc-af3

: "${RUN_ROOT:?Set RUN_ROOT to the staged AF3 output root}"
: "${AF3_CODE_ROOT:?Set AF3_CODE_ROOT; it must contain alphafold3_src}"
: "${AF3_MODEL_DIR:?Set AF3_MODEL_DIR to official AF3 parameters}"
: "${AF3_DB_DIR:?Set AF3_DB_DIR to official AF3 databases}"
: "${AF3_TMP_ROOT:?Set AF3_TMP_ROOT on project scratch}"

shard_index=${SLURM_ARRAY_TASK_ID:?Submit as an array over prepared shards}
shard=$(printf '%s/shards/shard_%02d' "$RUN_ROOT" "$shard_index")
if [[ ! -d "$shard" ]]; then
  echo "Missing shard directory: $shard" >&2
  exit 1
fi
shopt -s nullglob
inputs=("$shard"/*_data.json)
if (( ${#inputs[@]} == 0 )); then
  echo "Shard contains no cached AF3 JSONs: $shard" >&2
  exit 1
fi
for input in "${inputs[@]}"; do
  if [[ ! -f "$input" ]]; then
    echo "Missing cached shard input: $input" >&2
    exit 1
  fi
done

tmp_dir=${AF3_TMP_ROOT}/infer_${SLURM_JOB_ID}_${shard_index}
output_dir=$(printf '%s/output/shard_%02d' "$RUN_ROOT" "$shard_index")
mkdir -p "$tmp_dir" "$output_dir"
export TMPDIR="$tmp_dir"
cd "$AF3_CODE_ROOT/alphafold3_src"
python run_alphafold.py \
  --input_dir="$shard" \
  --model_dir="$AF3_MODEL_DIR" \
  --db_dir="$AF3_DB_DIR" \
  --output_dir="$output_dir" \
  --run_data_pipeline=false \
  --run_inference=true
echo "completed shard=$shard_index inputs=${#inputs[@]} output=$output_dir"
