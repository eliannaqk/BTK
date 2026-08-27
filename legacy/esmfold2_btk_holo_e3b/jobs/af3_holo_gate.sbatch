#!/bin/bash -l
# Score completed holo AF3 jobs, then submit apo AF3 only for holo survivors.
#SBATCH -A prio_ji225
#SBATCH -p priority
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --job-name=btk-af3-holo-gate

set -euo pipefail
umask 002

ROOT=${CAMPAIGN_ROOT:?CAMPAIGN_ROOT is required}
CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
BTK_HOME=/home/eqk3/MDK_mber/BTK
AF3_ENV=/home/eqk3/project_pi_mg269/eqk3/.conda-envs/oc-af3
HOLO_METRICS="$ROOT/af3_confirmation/holo_metrics.csv"
APO_CANDIDATES="$ROOT/af3_confirmation/apo_candidates.csv"
APO_ROOT="$ROOT/af3_confirmation/apo"
APO_MANIFEST="$APO_ROOT/task_manifest.tsv"
HOTSPOTS=A161,A172,A173,A175,A176,A179,A209,A213,A214,A217,A219,A221

source /home/eqk3/.hpc_env.sh
use_env "$AF3_ENV"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
mkdir -p "$ROOT/af3_confirmation/logs" "$APO_ROOT"

python "$BTK_HOME/handoff/pipeline_snapshot/generate_nanobody_af3_metrics.py" \
  --manifest "$ROOT/af3_candidates.csv" \
  --run-root "$ROOT/af3_confirmation/holo/output" \
  --job-prefix btk_holo_e3b_holo \
  --output "$HOLO_METRICS" \
  --hotspot-residues "$HOTSPOTS" \
  --hotspot-contact-cutoff 5.0
python "$CAMPAIGN_HOME/overlay/select_holo_confirmed.py" \
  --candidates "$ROOT/af3_candidates.csv" \
  --holo-metrics "$HOLO_METRICS" \
  --output "$APO_CANDIDATES" \
  --summary "$ROOT/af3_confirmation/holo_gate_summary.json" \
  --minimum-iptm 0.80 \
  --minimum-hotspot-hits 2

apo_count=$(awk 'END {print NR - 1}' "$APO_CANDIDATES")
if [[ "$apo_count" -eq 0 ]]; then
  python - "$ROOT/af3_confirmation/apo_submission.json" <<'PY'
import json
import sys
from pathlib import Path
Path(sys.argv[1]).write_text(json.dumps({"status": "no_holo_confirmed_candidates", "submitted": False}, indent=2) + "\n")
PY
  exit 0
fi

python "$CAMPAIGN_HOME/overlay/stage_af3_tasks.py" \
  --kind apo \
  --candidates "$APO_CANDIDATES" \
  --af3-root "$APO_ROOT" \
  --template "$BTK_HOME/handoff/templates/btk_apo_template.json" \
  --job-prefix btk_holo_e3b_apo \
  --stage-script "$BTK_HOME/handoff/pipeline_snapshot/run_af3_complex_nanobodies.py" \
  --model-seed 817950683

task_count=$(awk 'END {print NR - 1}' "$APO_MANIFEST")
[[ "$task_count" -eq "$apo_count" ]] || { echo "apo task count mismatch" >&2; exit 1; }
cache_job=$(sbatch --parsable --array="0-$((task_count - 1))" \
  --output="$ROOT/af3_confirmation/logs/apo-cache-%A_%a.out" \
  --export="ALL,AF3_TASK_MANIFEST=$APO_MANIFEST" \
  "$CAMPAIGN_HOME/jobs/af3_cache.sbatch")
cache_job=${cache_job%%;*}
infer_job=$(sbatch --parsable --dependency="afterok:$cache_job" --array="0-$((task_count - 1))" \
  --output="$ROOT/af3_confirmation/logs/apo-infer-%A_%a.out" \
  --export="ALL,AF3_TASK_MANIFEST=$APO_MANIFEST" \
  "$CAMPAIGN_HOME/jobs/af3_infer.sbatch")
infer_job=${infer_job%%;*}
collect_job=$(sbatch --parsable --dependency="afterok:$infer_job" \
  --output="$ROOT/af3_confirmation/logs/apo-collect-%j.out" \
  --export="ALL,CAMPAIGN_ROOT=$ROOT" \
  "$CAMPAIGN_HOME/jobs/af3_apo_collect.sbatch")
collect_job=${collect_job%%;*}
python - "$ROOT/af3_confirmation/apo_submission.json" "$apo_count" "$cache_job" "$infer_job" "$collect_job" <<'PY'
import json
import sys
from pathlib import Path
Path(sys.argv[1]).write_text(json.dumps({
    "status": "submitted",
    "submitted": True,
    "candidate_count": int(sys.argv[2]),
    "apo_cache_array_job": sys.argv[3],
    "apo_inference_array_job": sys.argv[4],
    "apo_collect_job": sys.argv[5],
}, indent=2, sort_keys=True) + "\n")
PY
