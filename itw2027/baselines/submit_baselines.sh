#!/bin/bash
# Submit a baseline campaign from the repository root:
#   bash itw2027/baselines/submit_baselines.sh <campaign dir> [concurrency] [cpus] [mem] [time] [indices]
# The campaign directory must hold tasks.json from baselines.py. Small, short
# array tasks backfill quickly; tasks checkpoint and resume when resubmitted.
# [indices] (e.g. 3,17,40-45) resubmits only those tasks.
set -euo pipefail
out="$(cd "${1:?Supply campaign directory}" && pwd)"
concurrency="${2:-200}"; cpus="${3:-2}"; mem="${4:-6G}"; wall="${5:-01:00:00}"; only="${6:-}"
test -f "$out/tasks.json"
module load Anaconda3
py=(conda run -p /data/gpfs/projects/punim2792/anaconda3/envs/torch28 python)
count=$("${py[@]}" -c 'import json,sys; print(len(json.load(open(sys.argv[1]))))' "$out/tasks.json")
stamp=$(date +%Y%m%d_%H%M%S)
mkdir -p logs "$out/source_$stamp"
cp itw2027/baselines/*.m itw2027/baselines/*.py itw2027/baselines/*.json \
   itw2027/baselines/*.slurm itw2027/baselines/*.sh "$out/source_$stamp/"
git rev-parse HEAD > "$out/source_$stamp/commit.txt"
export BL_OUT="$out" BL_MANIFEST="$out/tasks.json"
record="$out/jobs_$stamp.txt"
ids=()
if [[ -n "$only" ]]; then
    id=$(sbatch --parsable --array="${only}%${concurrency}" --cpus-per-task="$cpus" \
        --mem="$mem" --time="$wall" --export=ALL,BL_OFFSET=0 itw2027/baselines/bl_job.slurm)
    echo "retry=$id indices=$only" | tee -a "$record"; ids+=("${id%%;*}")
else
    for ((offset=0; offset<count; offset+=10000)); do
        last=$(( count-offset < 10000 ? count-offset-1 : 9999 ))
        id=$(sbatch --parsable --array="0-${last}%${concurrency}" --cpus-per-task="$cpus" \
            --mem="$mem" --time="$wall" --export=ALL,BL_OFFSET=$offset itw2027/baselines/bl_job.slurm)
        echo "array=$id offset=$offset tasks=$((last+1))" | tee -a "$record"; ids+=("${id%%;*}")
    done
fi
dependency=$(IFS=:; echo "afterany:${ids[*]}")
report=$(sbatch --parsable --dependency="$dependency" --export=ALL itw2027/baselines/bl_report.slurm)
echo "report=$report" | tee -a "$record"
