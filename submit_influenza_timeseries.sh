#!/bin/bash
#SBATCH --job-name=influenza_ts_sweep
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=10-00:00:00
#SBATCH --chdir=/hpc/dla_lti/jvanmeenen/ageingM
#SBATCH --output=logs/influenza_ts_sweep_%j.log

set -euo pipefail

# Optional output tag; the default preserves the existing figure filenames.
# Usage: sbatch submit_influenza_timeseries.sh [output_tag]
if [[ $# -gt 1 ]]; then
    echo "Usage: sbatch submit_influenza_timeseries.sh [output_tag]" >&2
    exit 2
fi
output_tag="${1:-figure4_baseline}"
[[ "$output_tag" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "Invalid output tag: $output_tag" >&2; exit 2; }

run_script="scripts/runs/ageing_influenza_timeseries.jl"
[[ -f "$run_script" ]] || { echo "Missing run script: $run_script" >&2; exit 2; }
echo "Run script: $run_script"
echo "Git revision: $(git rev-parse HEAD 2>/dev/null || printf 'unknown')"
if git rev-parse --is-inside-work-tree >/dev/null 2>&1 && ! git diff --quiet HEAD --; then
    echo "Warning: tracked working tree differs from HEAD" >&2
fi

# ==========================================
# Parameter combinations
# ==========================================

R0_VALUES=(1.5)
NU_VALUES=(1.0 0.5)  # Mean protection duration: 1 or 2 years
FIRST_AGES=(91 92 93 94 95 96 97 98 99)

# ==========================================
# Job information
# ==========================================

echo "=========================================="
echo "Influenza time-series parameter sweep"
echo "=========================================="
echo "Job started at: $(date)"
echo "Running on: $(hostname)"
echo "Working directory: $(pwd)"
echo "Slurm job ID: ${SLURM_JOB_ID}"
echo "Allocated CPUs: ${SLURM_CPUS_PER_TASK}"
echo ""

total=$((
    ${#R0_VALUES[@]} *
    ${#NU_VALUES[@]} *
    ${#FIRST_AGES[@]}
))

echo "R0 values: ${R0_VALUES[*]}"
echo "Nu values: ${NU_VALUES[*]}"
echo "First vaccination ages: ${FIRST_AGES[*]}"
echo "Output tag: $output_tag"
echo "Total simulations: $total"
echo ""

# ==========================================
# Julia environment
# ==========================================

export OPENBLAS_NUM_THREADS=1
export JULIA_CPU_TARGET=generic
export JULIA_NUM_PRECOMPILE_TASKS=1

echo "Julia version:"
"$HOME/.juliaup/bin/julia" --version

# Dependencies should be instantiated before
# submitting the job, not inside the sweep.

# ==========================================
# Run parameter combinations
# ==========================================

count=0
sweep_start=$SECONDS

for R0 in "${R0_VALUES[@]}"; do
    for nu in "${NU_VALUES[@]}"; do
        for first_age_s in "${FIRST_AGES[@]}"; do

            count=$((count + 1))

            echo ""
            echo "=========================================="
            echo "Simulation $count / $total"
            echo "=========================================="
            echo "R0: $R0"
            echo "Nu: $nu (mean duration: 1/nu years)"
            echo "First vaccination age: $first_age_s"
            echo "Started at: $(date)"
            echo ""

            sim_start=$SECONDS

            srun "$HOME/.juliaup/bin/julia" \
                --startup-file=no \
                --project=. \
                --threads="${SLURM_CPUS_PER_TASK}" \
                "$run_script" \
                "$R0" "$nu" "$first_age_s" "$output_tag"

            sim_elapsed=$((SECONDS - sim_start))

            echo ""
            echo "Completed simulation $count / $total"
            echo "Elapsed time: $((sim_elapsed / 60)) min $((sim_elapsed % 60)) sec"
            echo "Finished at: $(date)"

        done
    done
done

# ==========================================
# Final summary
# ==========================================

sweep_elapsed=$((SECONDS - sweep_start))

echo ""
echo "=========================================="
echo "All $total simulations completed"
echo "=========================================="
echo "Total elapsed time: $((sweep_elapsed / 3600)) h $(((sweep_elapsed % 3600) / 60)) min"
echo "Job finished at: $(date)"
