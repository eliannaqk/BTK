#!/bin/bash -l
#SBATCH -J btk-af3-cache
#SBATCH -A pi_mg269
#SBATCH -p day
#SBATCH --array=0-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH -o slurm-%A_%a.out

set -euo pipefail
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export CUDA_VISIBLE_DEVICES=""
export JAX_PLATFORMS=cpu
source /home/eqk3/.hpc_env.sh
conda activate oc-af3

: "${RUN_ROOT:?Set RUN_ROOT to the staged AF3 output root}"
: "${AF3_CODE_ROOT:?Set AF3_CODE_ROOT; it must contain alphafold3_src}"
: "${AF3_MODEL_DIR:?Set AF3_MODEL_DIR to official AF3 parameters}"
: "${AF3_DB_DIR:?Set AF3_DB_DIR to official AF3 databases}"
: "${AF3_TMP_ROOT:?Set AF3_TMP_ROOT on project scratch}"

manifest=${MANIFEST:-${RUN_ROOT}/manifest.tsv}
task_index=${SLURM_ARRAY_TASK_ID:?Submit as an array over manifest rows}
line=$(tail -n +2 "$manifest" | sed -n "$((task_index + 1))p")
IFS=$'\t' read -r _ condition design_id job_name json_path cache_json_path summary_json_path model_cif_path <<< "$line"
if [[ -z "${job_name:-}" || ! -f "$json_path" ]]; then
  echo "Could not resolve task ${task_index} from ${manifest}" >&2
  exit 1
fi

tmp_dir=${AF3_TMP_ROOT}/cache_${SLURM_JOB_ID}_${task_index}
mkdir -p "$RUN_ROOT/cache" "$RUN_ROOT/cache_raw" "$tmp_dir"
export TMPDIR="$tmp_dir"
cd "$AF3_CODE_ROOT/alphafold3_src"
python run_alphafold.py \
  --json_path="$json_path" \
  --model_dir="$AF3_MODEL_DIR" \
  --db_dir="$AF3_DB_DIR" \
  --output_dir="$RUN_ROOT/cache_raw" \
  --run_data_pipeline=true \
  --run_inference=false

generated="$RUN_ROOT/cache_raw/$job_name/${job_name}_data.json"
if [[ ! -f "$generated" ]]; then
  echo "AF3 data pipeline did not create $generated" >&2
  exit 1
fi
cp -p "$generated" "$cache_json_path"
echo "cached condition=$condition design=$design_id path=$cache_json_path"
