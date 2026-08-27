#!/bin/bash -l
#SBATCH -J btkfld_an
#SBATCH -A pi_ji225
#SBATCH -p day_amd
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH -o /home/eqk3/MDK_mber/BTK/full_length_dsasa_af3/jobs/analyze-%j.out

set -euo pipefail
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
source /home/eqk3/.hpc_env.sh >/dev/null 2>&1 || true
conda activate oc-af3
cd /home/eqk3/MDK_mber/BTK
python full_length_dsasa_af3/compute_full_length_dsasa.py
python reports/build_hotspot_designations.py
python reports/update_live_status.py
