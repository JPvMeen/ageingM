#!/bin/bash
#SBATCH --job-name=ageing_influenza_v100_coverage80_f005
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=10-00:00:00
#SBATCH --chdir=/hpc/dla_lti/jvanmeenen/ageingM
#SBATCH --output=logs/ageing_influenza_v100_coverage80_f005_%j.log

set -euo pipefail

run_script="scripts/runs/ageing_influenza_v100_coverage80_f005.jl"
[[ -f "$run_script" ]] || { echo "Missing run script: $run_script" >&2; exit 2; }
echo "Run script: $run_script"
echo "Git revision: $(git rev-parse HEAD 2>/dev/null || printf 'unknown')"
if git rev-parse --is-inside-work-tree >/dev/null 2>&1 && ! git diff --quiet HEAD --; then
    echo "Warning: tracked working tree differs from HEAD" >&2
fi

echo "Job started at: $(date)"
echo "Running on: $(hostname)"
echo "Working directory: $(pwd)"
echo "Allocated CPUs: ${SLURM_CPUS_PER_TASK}"

export OPENBLAS_NUM_THREADS=1
export JULIA_CPU_TARGET=generic
export JULIA_NUM_PRECOMPILE_TASKS=1

echo "Julia version:"
"$HOME/.juliaup/bin/julia" --version

echo "Preparing project dependencies..."
srun "$HOME/.juliaup/bin/julia" \
    --startup-file=no \
    --project=. \
    --threads="${SLURM_CPUS_PER_TASK}" \
    -e 'import Pkg; Pkg.instantiate(); Pkg.precompile()'

echo "Starting simulation at: $(date)"
srun "$HOME/.juliaup/bin/julia" \
    --startup-file=no \
    --project=. \
    --threads="${SLURM_CPUS_PER_TASK}" \
    "$run_script"

echo "Job finished at: $(date)"
