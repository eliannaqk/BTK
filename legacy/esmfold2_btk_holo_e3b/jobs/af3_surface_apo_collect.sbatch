#!/bin/bash -l
# Complete apo AF3 and report BTK--VHH holo-versus-apo selectivity.
#SBATCH -A prio_ji225
#SBATCH -p priority
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --job-name=btk-af3-surface-collect

set -euo pipefail
umask 002

ROOT=${CAMPAIGN_ROOT:?CAMPAIGN_ROOT is required}
CAMPAIGN_HOME=/home/eqk3/MDK_mber/BTK/esmfold2_btk_holo_e3b
BTK_HOME=/home/eqk3/MDK_mber/BTK
AF3_ENV=/home/eqk3/project_pi_mg269/eqk3/.conda-envs/oc-af3

source /home/eqk3/.hpc_env.sh
use_env "$AF3_ENV"
export PYTHONNOUSERSITE=1 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

HOTSPOTS=$(python - "$ROOT/campaign_manifest.json" <<'PY'
import json
import sys
manifest = json.load(open(sys.argv[1]))
print(",".join(f"A{int(position)}" for position in manifest["af3_confirmation"]["hotspot_sequence_positions_1based"]))
PY
)

python "$BTK_HOME/handoff/pipeline_snapshot/generate_nanobody_af3_metrics.py" \
  --manifest "$ROOT/af3_confirmation/apo_candidates.csv" \
  --run-root "$ROOT/af3_confirmation/apo/output" \
  --job-prefix btk_surface_e3b_apo \
  --output "$ROOT/af3_confirmation/apo_metrics.csv" \
  --hotspot-residues "$HOTSPOTS" \
  --hotspot-contact-cutoff 5.0
python "$CAMPAIGN_HOME/overlay/compute_btk_vhh_ligand_selectivity.py" \
  --holo-metrics "$ROOT/af3_confirmation/holo_metrics.csv" \
  --apo-metrics "$ROOT/af3_confirmation/apo_metrics.csv" \
  --candidates "$ROOT/af3_confirmation/apo_candidates.csv" \
  --output "$ROOT/af3_confirmation/ligand_selectivity.csv" \
  --summary-json "$ROOT/af3_confirmation/ligand_selectivity_summary.json" \
  --otsu-bins 32 \
  --fallback-threshold 0.05 \
  --minimum-holo-btk-vhh-iptm 0.80 \
  --strict-minimum-holo-btk-vhh-iptm
touch "$ROOT/af3_confirmation/APO_AF3_COMPLETE"
python - "$ROOT/af3_confirmation/completion.json" <<'PY'
import json
import sys
from pathlib import Path
root = Path(sys.argv[1]).parent
selectivity = root / "ligand_selectivity.csv"
rows = max(0, sum(1 for _ in selectivity.open()) - 1) if selectivity.exists() else 0
Path(sys.argv[1]).write_text(json.dumps({
    "status": "complete",
    "mandatory_holo_then_apo_af3": True,
    "interface_metric": "AF3 chain_pair_iptm[target A][binder B]",
    "ligand_selectivity_rows": rows,
    "selectivity_csv": str(selectivity),
}, indent=2, sort_keys=True) + "\n")
PY
