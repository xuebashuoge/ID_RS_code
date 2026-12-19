#!/bin/bash
# Summarize whatever finished (afterany) and plot.
#SBATCH --job-name=bl_report
#SBATCH --partition=sapphire,cascade
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/bl_report_%j.out
#SBATCH --error=logs/bl_report_%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
module load Anaconda3
py=(conda run -p /data/gpfs/projects/punim2792/anaconda3/envs/torch28 python)
"${py[@]}" itw2027/baselines/baselines.py summarize --out "$BL_OUT" --partial
"${py[@]}" itw2027/baselines/baselines.py plot --out "$BL_OUT"
