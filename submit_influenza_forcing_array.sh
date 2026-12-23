#!/bin/bash
set -euo pipefail

# ==========================================
# Experiment configuration
# ==========================================

coverage="${1:-80}"
experiment="forcing"

export INFLUENZA_FORCING_VALUES="0.0,0.05,0.10,0.15,0.20,0.30"
export INFLUENZA_ALPHA_SEEDS="97"
export INFLUENZA_SPLIT_ON="forcing_values"

max_parallel=3

# ==========================================
# Array submission
# ==========================================

case "$coverage" in
    30|80) ;;
    *) echo "Coverage must be 30 or 80" >&2; exit 2 ;;
esac

cd "$(dirname "$0")"

array_script="test_ageing_influenza_array.sh"
merge_script="test_merge_influenza_sweeps.sh"
run_script="scripts/runs/ageing_influenza_array.jl"

mkdir -p logs output/array_parts/plans

# Prepare batch manifest and determine array size
export INFLUENZA_PLAN
INFLUENZA_PLAN=$(mktemp "$PWD/output/array_parts/plans/plan_XXXXXXXX")

if ! n_tasks=$("$HOME/.juliaup/bin/julia" \
    --startup-file=no \
    --project=. \
    "$run_script" --prepare "$coverage" "$INFLUENZA_PLAN"); then

    rm -f "$INFLUENZA_PLAN"
    exit 2

fi

[[ "$n_tasks" =~ ^[1-9][0-9]*$ ]] || {
    echo "Invalid task count: $n_tasks" >&2
    exit 2
}

# Submit array
array_submission=$(sbatch --parsable \
    --job-name="influenza_c${coverage}_${experiment}_array" \
    --array="1-${n_tasks}%${max_parallel}" \
    --export=ALL \
    "$array_script")

array_id="${array_submission%%;*}"

[[ "$array_id" =~ ^[0-9]+$ ]] || {
    echo "Invalid array job ID: $array_id" >&2
    exit 2
}

echo "Array job ID: ${array_id}"
echo "Number of tasks: ${n_tasks}"

# Preserve batch manifest
batch_dir="output/array_parts/coverage${coverage}_batch${array_id}"
mkdir -p "$batch_dir"

[[ ! -e "$batch_dir/plan.toml" ]] || {
    echo "Batch manifest already exists" >&2
    exit 2
}

cp "$INFLUENZA_PLAN" "$batch_dir/plan.toml"

# Submit automatic merge
merge_submission=$(sbatch --parsable \
    --job-name="influenza_c${coverage}_${experiment}_merge" \
    --dependency="afterok:${array_id}" \
    --export="ALL,INFLUENZA_COVERAGE=${coverage},INFLUENZA_BATCH_ID=${array_id}" \
    "$merge_script")

merge_id="${merge_submission%%;*}"

echo "Merge job ID: ${merge_id}"
echo "Batch manifest: $batch_dir/plan.toml"