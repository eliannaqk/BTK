#!/bin/bash -l
#SBATCH -J btkfld_in
#SBATCH -A prio_ji225
#SBATCH -p priority_gpu
#SBATCH --gres=gpu:h200:1
#SBATCH --array=0-1%2
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH -o /home/eqk3/MDK_mber/BTK/full_length_dsasa_af3/jobs/infer-%A_%a.out

set -euo pipefail
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
for _v in $(env | sed -n 's/^\(CONDA_[^=]*\)=.*/\1/p'); do unset "${_v}"; done
unset VIRTUAL_ENV PYTHONHOME PYTHONPATH
hash -r
source /home/eqk3/.hpc_env.sh >/dev/null 2>&1 || true
export CONDA_PREFIX=/home/eqk3/project_pi_mg269/eqk3/.conda-envs/oc-af3
export PATH="$CONDA_PREFIX/bin:$PATH"
export PYTHONNOUSERSITE=1
PYTHON_BIN=$(command -v python)

MANIFEST=/home/eqk3/scratch_pi_ji225/eqk3/btk_full_length_dsasa_af3/manifest.tsv
AF3_CODE_ROOT=/home/eqk3/MDK_mber/mber-open/af3_workspace
MODEL_DIR=/home/eqk3/project_pi_mg269/eqk3/alphafold3
DB_DIR=/home/eqk3/project_pi_mg269/eqk3/public_databases
RUN_ROOT=/home/eqk3/scratch_pi_ji225/eqk3/btk_full_length_dsasa_af3
TMP_BASE=/home/eqk3/scratch_pi_mg269/eqk3/btk_full_length_dsasa_af3/tmp/infer_${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID:-0}
mkdir -p "$RUN_ROOT/output" "$TMP_BASE"

line=$(tail -n +2 "$MANIFEST" | sed -n "$((SLURM_ARRAY_TASK_ID + 1))p")
IFS=$'\t' read -r task_index condition job_name json_path cache_json_path summary_json_path model_cif_path job_output_dir <<< "$line"
if [[ -z "${job_name:-}" ]]; then
  echo "Failed to resolve manifest row for task ${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi
if [[ ! -f "$cache_json_path" ]]; then
  echo "Missing cache JSON for $job_name: $cache_json_path" >&2
  exit 1
fi
if [[ -d "$job_output_dir" && ! -f "$summary_json_path" ]]; then
  rm -rf "$job_output_dir"
fi

export TMPDIR="$TMP_BASE"
cd "$AF3_CODE_ROOT/alphafold3_src"
"$PYTHON_BIN" run_alphafold.py \
  --json_path="$cache_json_path" \
  --model_dir="$MODEL_DIR" \
  --output_dir="$RUN_ROOT/output" \
  --run_data_pipeline=false \
  --run_inference=true \
  --db_dir="$DB_DIR"
echo "Inferred $condition: $job_name"
