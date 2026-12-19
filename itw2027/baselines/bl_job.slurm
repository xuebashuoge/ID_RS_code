#!/bin/bash
# One manifest task per array index (plus BL_OFFSET for arrays above 10000).
#SBATCH --job-name=bl
#SBATCH --partition=sapphire,cascade
#SBATCH --output=logs/bl_%A_%a.out
#SBATCH --error=logs/bl_%A_%a.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load "${ITW_MATLAB_MODULE:-MATLAB/2024b_Update_3}"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
index=$((SLURM_ARRAY_TASK_ID + ${BL_OFFSET:-0}))
matlab -batch "addpath('itw2027/baselines'); bl_run(getenv('BL_MANIFEST'),${index},getenv('BL_OUT'));"
