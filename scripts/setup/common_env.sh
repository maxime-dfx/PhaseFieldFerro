#!/usr/bin/env bash
# =============================================================================
# common_env.sh — Shared runtime environment for SLURM / Linux runs
#
# Usage (source, do not execute):
#   source scripts/setup/common_env.sh <standard|release|pardiso|tracy|pardiso_tracy|pardiso_petsc>
#
# Exports:
#   PFF_PROJECT_ROOT  Repository root path
#   PFF_BUILD_DIR     Selected build directory
#   PFF_BINARY        Path to PhaseFieldFerro executable
# =============================================================================
set -euo pipefail

PFF_VARIANT="${1:?Usage: source common_env.sh <standard|release|pardiso|tracy|pardiso_tracy|pardiso_petsc>}"
PFF_PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

if [[ -f /etc/profile.d/z99-modules.sh ]]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/z99-modules.sh
fi
if command -v module >/dev/null 2>&1; then
    module purge
fi

case "$PFF_VARIANT" in
    standard|release)
        PFF_BUILD_DIR="${PFF_PROJECT_ROOT}/build"
        PFF_USE_MKL=0
        ;;
    pardiso)
        PFF_BUILD_DIR="${PFF_PROJECT_ROOT}/build_pardiso"
        PFF_USE_MKL=1
        ;;
    tracy)
        PFF_BUILD_DIR="${PFF_PROJECT_ROOT}/build_tracy"
        PFF_USE_MKL=0
        ;;
    pardiso_tracy)
        PFF_BUILD_DIR="${PFF_PROJECT_ROOT}/build_pardiso_tracy"
        PFF_USE_MKL=1
        ;;
    pardiso_petsc)
        PFF_BUILD_DIR="${PFF_PROJECT_ROOT}/build_pardiso_petsc"
        PFF_USE_MKL=1
        export FI_PROVIDER="${FI_PROVIDER:-tcp}"
        export I_MPI_FABRICS="${I_MPI_FABRICS:-shm}"
        ;;
    *)
        echo "[common_env] Unknown variant: $PFF_VARIANT (expected: standard|release|pardiso|tracy|pardiso_tracy|pardiso_petsc)" >&2
        return 1 2>/dev/null || exit 1
        ;;
esac

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-${OMP_NUM_THREADS:-4}}"
export OMP_PROC_BIND="${OMP_PROC_BIND:-close}"
export OMP_PLACES="${OMP_PLACES:-cores}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"

if [[ "$PFF_USE_MKL" -eq 1 ]]; then
    if command -v module >/dev/null 2>&1; then
        module load mkl/latest || true
    fi
    export MKL_THREADING_LAYER="${MKL_THREADING_LAYER:-GNU}"
    export MKL_INTERFACE_LAYER="${MKL_INTERFACE_LAYER:-LP64}"
    export MKL_DYNAMIC="${MKL_DYNAMIC:-FALSE}"
    export MKL_NUM_THREADS="${MKL_NUM_THREADS:-$OMP_NUM_THREADS}"
fi

if [[ -n "${DEPS_ROOT:-}" && -d "${DEPS_ROOT}/install/suitesparse-install/lib" ]]; then
    export LD_LIBRARY_PATH="${DEPS_ROOT}/install/suitesparse-install/lib:${LD_LIBRARY_PATH:-}"
fi

PFF_BINARY="${PFF_BUILD_DIR}/PhaseFieldFerro"
if [[ ! -x "$PFF_BINARY" ]]; then
    echo "[common_env] WARNING: executable not found: $PFF_BINARY" >&2
fi

export PFF_PROJECT_ROOT PFF_BUILD_DIR PFF_BINARY
echo "[common_env] variant=$PFF_VARIANT build_dir=$PFF_BUILD_DIR OMP_NUM_THREADS=$OMP_NUM_THREADS MKL=$PFF_USE_MKL"
