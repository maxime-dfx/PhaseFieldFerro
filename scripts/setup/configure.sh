#!/usr/bin/env bash
# =============================================================================
# configure.sh — Portable CMake configuration helper for PhaseFieldFerro
#
# Options:
#   --pardiso          Enable Intel MKL PARDISO LLT direct solver
#   --petsc            Enable PETSc / Hypre BoomerAMG iterative solver
#   --tracy            Enable Tracy real-time profiling
#   --build-dir <dir>  Override output build directory
#   -- <args...>       Extra CMake flags forwarded verbatim
#
# Examples:
#   ./scripts/setup/configure.sh                     -> ./build
#   ./scripts/setup/configure.sh --pardiso           -> ./build_pardiso
#   ./scripts/setup/configure.sh --pardiso --tracy   -> ./build_pardiso_tracy
# =============================================================================
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

USE_PARDISO="OFF"
USE_PETSC="OFF"
ENABLE_PROFILING="OFF"
BUILD_DIR=""
EXTRA_ARGS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        --pardiso)   USE_PARDISO="ON"; shift ;;
        --petsc)     USE_PETSC="ON"; shift ;;
        --tracy)     ENABLE_PROFILING="ON"; shift ;;
        --build-dir) BUILD_DIR="$2"; shift 2 ;;
        --)          shift; EXTRA_ARGS+=("$@"); break ;;
        *)           echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

if [[ -z "$BUILD_DIR" ]]; then
    DIR_SUFFIX=""
    [[ "$USE_PARDISO" == "ON" ]] && DIR_SUFFIX="${DIR_SUFFIX}_pardiso"
    [[ "$USE_PETSC" == "ON" ]]   && DIR_SUFFIX="${DIR_SUFFIX}_petsc"
    [[ "$ENABLE_PROFILING" == "ON" ]] && DIR_SUFFIX="${DIR_SUFFIX}_tracy"
    BUILD_DIR="${PROJECT_ROOT}/build${DIR_SUFFIX}"
fi

GENERATOR_ARGS=()
if command -v ninja >/dev/null 2>&1; then
    GENERATOR_ARGS=(-G Ninja)
fi

echo "=== CMake Configuration ==="
echo "Source dir : $PROJECT_ROOT"
echo "Build dir  : $BUILD_DIR"
echo "PARDISO    : $USE_PARDISO"
echo "PETSc      : $USE_PETSC"
echo "Tracy      : $ENABLE_PROFILING"
[[ ${#EXTRA_ARGS[@]} -gt 0 ]] && echo "Extra args : ${EXTRA_ARGS[*]}"
echo "==========================="

cmake -S "$PROJECT_ROOT" -B "$BUILD_DIR" "${GENERATOR_ARGS[@]}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DUSE_PARDISO="$USE_PARDISO" \
    -DUSE_PETSC="$USE_PETSC" \
    -DENABLE_PROFILING="$ENABLE_PROFILING" \
    "${EXTRA_ARGS[@]}"

echo
echo "Configuration complete. Build with:"
echo "  cmake --build $BUILD_DIR -j"
