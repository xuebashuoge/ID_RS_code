#!/bin/bash
# Smoke test of the baseline codes on Spartan; prints per-frame timings used
# to size the array shards. Submit from the repository root:
#   sbatch itw2027/baselines/bl_smoke.slurm
#SBATCH --job-name=bl_smoke
#SBATCH --partition=sapphire,cascade
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --output=logs/bl_smoke_%j.out
#SBATCH --error=logs/bl_smoke_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load "${ITW_MATLAB_MODULE:-MATLAB/2024b_Update_3}"
matlab -batch "addpath('itw2027/baselines'); test_baselines;"
