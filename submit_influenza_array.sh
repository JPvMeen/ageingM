#!/bin/bash
# Submit a parameter-sweep array and automatically merge all successful tasks.
# Usage: bash submit_influenza_array.sh <30|80> [split_on]
set -euo pipefail

coverage="${1:-}"
case "$coverage" in
    30|80) ;;
    *) echo "Usage: bash submit_influenza_array.sh <30|80> [split_on]" >&2; exit 2 ;;
esac
export INFLUENZA_SPLIT_ON="${2:-${INFLUENZA_SPLIT_ON:-forcing_values}}"

cd "$(dirname "$0")"
array_script="test_ageing_influenza_array.sh"
merge_script="test_merge_influenza_sweeps.sh"
run_script="scripts/runs/ageing_influenza_array.jl"
for script in "$array_script" "$merge_script" "$run_script"; do
    [[ -f "$script" ]] || { echo "Missing script: $script" >&2; exit 2; }
done
mkdir -p logs output/array_parts/plans
max_parallel="${INFLUENZA_MAX_PARALLEL:-3}"
[[ "$max_parallel" =~ ^[1-9][0-9]*$ ]] || { echo "INFLUENZA_MAX_PARALLEL must be a positive integer" >&2; exit 2; }

# Freeze settings before submitting; the workers all read the same manifest.
export INFLUENZA_PLAN
INFLUENZA_PLAN=$(mktemp "$PWD/output/array_parts/plans/plan_XXXXXXXX")
if ! n_tasks=$("$HOME/.juliaup/bin/julia" --startup-file=no --project=. \
    "$run_script" --prepare "$coverage" "$INFLUENZA_PLAN"); then
    rm -f "$INFLUENZA_PLAN"
    exit 2
fi
[[ "$n_tasks" =~ ^[1-9][0-9]*$ ]] || { echo "Invalid task count: $n_tasks" >&2; exit 2; }

array_submission=$(sbatch --parsable \
    --job-name="influenza_c${coverage}_array" \
    --array="1-${n_tasks}%${max_parallel}" \
    --export=ALL \
    "$array_script")
array_id="${array_submission%%;*}"
[[ "$array_id" =~ ^[0-9]+$ ]] || { echo "Invalid array job ID: $array_id" >&2; exit 2; }
echo "Array job ID: ${array_id} (coverage ${coverage}%, tasks: ${n_tasks}, split: ${INFLUENZA_SPLIT_ON}, max concurrent: ${max_parallel})"

# Workers read the original plan; keep an identical copy with the batch outputs
# for automatic or later manual merging using only the coverage and job ID.
batch_dir="output/array_parts/coverage${coverage}_batch${array_id}"
mkdir -p "$batch_dir"
[[ ! -e "$batch_dir/plan.toml" ]] || { echo "Batch manifest already exists" >&2; exit 2; }
cp "$INFLUENZA_PLAN" "$batch_dir/plan.toml"

merge_submission=$(sbatch --parsable \
    --job-name="influenza_c${coverage}_merge" \
    --dependency="afterok:${array_id}" \
    --export="ALL,INFLUENZA_COVERAGE=${coverage},INFLUENZA_BATCH_ID=${array_id}" \
    "$merge_script")
merge_id="${merge_submission%%;*}"
echo "Merge job ID: ${merge_id} (runs after all array tasks succeed)"
echo "Batch manifest: $batch_dir/plan.toml"
echo "Results will be in: output/*_coverage${coverage}_batch${array_id}.csv"
echo "Progress: squeue -u \"\$USER\""
