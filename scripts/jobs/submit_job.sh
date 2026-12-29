#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --job-name=PhaseFieldFerro
#SBATCH --output=%x-%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
# =============================================================================
# submit_job.sh — Unified SLURM job launcher for PhaseFieldFerro
#
# Usage:
#   sbatch scripts/jobs/submit_job.sh [variant] [config.toml]
#
# Variants: standard | release | pardiso | tracy | pardiso_tracy | pardiso_petsc
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"

VARIANT="${1:-pardiso}"
CONFIG="${2:-${PROJECT_ROOT}/input/config.toml}"
CONFIG="$(readlink -f "$CONFIG")"

if [[ "$VARIANT" == *"tracy"* ]]; then
    export OMP_PROC_BIND="${OMP_PROC_BIND:-close}"
else
    export OMP_PROC_BIND="${OMP_PROC_BIND:-spread}"
fi

# shellcheck disable=SC1091
source "${SCRIPT_DIR}/../setup/common_env.sh" "$VARIANT"

echo "Starting PhaseFieldFerro ($VARIANT) on $OMP_NUM_THREADS threads (host: $(hostname))..."
echo "Config: $CONFIG"
cd "$PFF_BUILD_DIR"
"$PFF_BINARY" "$CONFIG"
echo "Simulation finished."
