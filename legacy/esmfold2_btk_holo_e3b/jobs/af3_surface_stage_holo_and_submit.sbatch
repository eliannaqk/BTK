#!/bin/bash -l
# Stage official AF3 holo jobs for generator-qualified BTK surface binders.
# Every candidate above the strict generator threshold gets holo AF3; apo is
# submitted automatically for native-AF3 holo survivors.
#SBATCH -A prio_ji225
#SBATCH -p priority
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --job-name=btk-af3-surface-stage

set -euo pipefail
umask 002

ROOT=${CAMPAIGN_ROOT:?CAMPAIGN_ROOT is required}
CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
BTK_HOME=/home/eqk3/MDK_mber/BTK
AF3_ENV=/home/eqk3/project_pi_mg269/eqk3/.conda-envs/oc-af3
HOLO_ROOT="$ROOT/af3_confirmation/holo"
MANIFEST="$HOLO_ROOT/task_manifest.tsv"

source /home/eqk3/.hpc_env.sh
use_env "$AF3_ENV"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
mkdir -p "$ROOT/af3_confirmation/logs" "$HOLO_ROOT"

candidate_count=$(python - "$ROOT/af3_candidates.csv" <<'PY'
import csv
import sys
with open(sys.argv[1], newline="") as handle:
    print(sum(1 for row in csv.DictReader(handle) if row.get("design_id") and row.get("binder_seq")))
PY
)
if [[ "$candidate_count" -eq 0 ]]; then
  python - "$ROOT/af3_confirmation/holo_submission.json" <<'PY'
import json
import sys
from pathlib import Path
Path(sys.argv[1]).write_text(json.dumps({"status": "no_generator_candidates", "submitted": False}, indent=2) + "\n")
PY
  exit 0
fi

python "$CAMPAIGN_HOME/overlay/stage_af3_tasks.py" \
  --kind holo \
  --candidates "$ROOT/af3_candidates.csv" \
  --af3-root "$HOLO_ROOT" \
  --template "$BTK_HOME/handoff/templates/btk_holo_full_pipeline_template.json" \
  --job-prefix btk_surface_e3b_holo \
  --stage-script "$BTK_HOME/handoff/pipeline_snapshot/run_af3_complex_nanobodies.py" \
  --model-seed 817950683

task_count=$(awk 'END {print NR - 1}' "$MANIFEST")
[[ "$task_count" -gt 0 ]] || { echo "holo task manifest is empty" >&2; exit 1; }
shard_count=$(( task_count < 3 ? task_count : 3 ))
cache_job=$(sbatch --parsable --array="0-$((task_count - 1))" \
  --output="$ROOT/af3_confirmation/logs/holo-cache-%A_%a.out" \
  --export="ALL,AF3_TASK_MANIFEST=$MANIFEST" \
  "$CAMPAIGN_HOME/jobs/af3_cache.sbatch")
cache_job=${cache_job%%;*}
infer_job=$(sbatch --parsable --dependency="afterok:$cache_job" --array="0-$((shard_count - 1))" \
  --output="$ROOT/af3_confirmation/logs/holo-infer-%A_%a.out" \
  --export="ALL,AF3_TASK_MANIFEST=$MANIFEST,AF3_ROOT=$HOLO_ROOT,AF3_SHARD_COUNT=$shard_count" \
  "$CAMPAIGN_HOME/jobs/af3_surface_infer_packed.sbatch")
infer_job=${infer_job%%;*}
gate_job=$(sbatch --parsable --dependency="afterok:$infer_job" \
  --output="$ROOT/af3_confirmation/logs/holo-gate-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT" \
  "$CAMPAIGN_HOME/jobs/af3_surface_holo_gate.sbatch")
gate_job=${gate_job%%;*}
python - "$ROOT/af3_confirmation/holo_submission.json" "$candidate_count" "$shard_count" "$cache_job" "$infer_job" "$gate_job" <<'PY'
import json
import sys
from pathlib import Path
Path(sys.argv[1]).write_text(json.dumps({
    "status": "submitted",
    "submitted": True,
    "candidate_count": int(sys.argv[2]),
    "packed_h200_inference_shards": int(sys.argv[3]),
    "holo_cache_array_job": sys.argv[4],
    "holo_inference_array_job": sys.argv[5],
    "holo_gate_job": sys.argv[6],
}, indent=2, sort_keys=True) + "\n")
PY
