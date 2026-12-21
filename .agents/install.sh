#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# Install required C++ and Python dependencies on Debian/Ubuntu systems
if command -v apt-get >/dev/null 2>&1; then
    PKGS=(
        cmake
        g++
        libeigen3-dev
        libgmsh-dev
        libsuitesparse-dev
        libmimalloc-dev
        python3-numpy
        python3-matplotlib
    )
    MISSING=()
    for pkg in "${PKGS[@]}"; do
        if ! dpkg -s "$pkg" >/dev/null 2>&1; then
            MISSING+=("$pkg")
        fi
    done
    if [ "${#MISSING[@]}" -gt 0 ]; then
        sudo DEBIAN_FRONTEND=noninteractive apt-get update
        sudo DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "${MISSING[@]}"
    fi
fi

# Map system-installed dependencies into the DEPS_ROOT layout expected by CMakeLists.txt
DEPS_ROOT="${DEPS_ROOT:-$HOME/dependances_pour_serveur}"
LIBDIR="/usr/lib/$(uname -m)-linux-gnu"
if [ ! -d "$LIBDIR" ]; then
    LIBDIR="/usr/lib"
fi

mkdir -p \
    "$DEPS_ROOT/install/eigen" \
    "$DEPS_ROOT/install/gmsh-sdk" \
    "$DEPS_ROOT/install/suitesparse-install" \
    "$DEPS_ROOT/install/mimalloc-install/lib/cmake" \
    "$DEPS_ROOT/src/tracy-0.13.1-src/public"

if [ ! -e "$DEPS_ROOT/install/eigen/include/Eigen/Core" ] && [ -d /usr/include/eigen3 ]; then
    ln -sfn /usr/include/eigen3 "$DEPS_ROOT/install/eigen/include"
fi

if [ ! -e "$DEPS_ROOT/install/gmsh-sdk/include/gmsh.h" ] && [ -f /usr/include/gmsh.h ]; then
    ln -sfn /usr/include "$DEPS_ROOT/install/gmsh-sdk/include"
fi

if [ ! -e "$DEPS_ROOT/install/gmsh-sdk/lib/libgmsh.so" ] && [ -e "$LIBDIR/libgmsh.so" ]; then
    ln -sfn "$LIBDIR" "$DEPS_ROOT/install/gmsh-sdk/lib"
fi

if [ ! -e "$DEPS_ROOT/install/suitesparse-install/include/cholmod.h" ] && [ -d /usr/include/suitesparse ]; then
    ln -sfn /usr/include/suitesparse "$DEPS_ROOT/install/suitesparse-install/include"
fi

if [ ! -e "$DEPS_ROOT/install/suitesparse-install/lib/libcholmod.so" ] && [ -e "$LIBDIR/libcholmod.so" ]; then
    ln -sfn "$LIBDIR" "$DEPS_ROOT/install/suitesparse-install/lib"
fi

if [ ! -e "$DEPS_ROOT/install/mimalloc-install/lib/cmake/mimalloc-2.1/mimalloc-config.cmake" ] \
    && [ ! -e "$DEPS_ROOT/install/mimalloc-install/lib/cmake/mimalloc-2.4/mimalloc-config.cmake" ] \
    && [ -d "$LIBDIR/cmake/mimalloc" ]; then
    ln -sfn "$LIBDIR/cmake/mimalloc" "$DEPS_ROOT/install/mimalloc-install/lib/cmake/mimalloc-2.1"
fi

# Persist DEPS_ROOT in ~/.bashrc (ensuring non-interactive shells load it)
if [ -f "$HOME/.bashrc" ]; then
    sed -i '/case \$- in/,/esac/d' "$HOME/.bashrc" 2>/dev/null || true
    grep -qxF 'export DEPS_ROOT="$HOME/dependances_pour_serveur"' "$HOME/.bashrc" \
        || echo 'export DEPS_ROOT="$HOME/dependances_pour_serveur"' >> "$HOME/.bashrc"
fi

# Configure and build the standard Release target (OpenMP + CHOLMOD + mimalloc + Gmsh)
bash "$REPO_ROOT/scripts/setup/configure.sh"
cmake --build "$HOME/Min/build_standard" -j"$(nproc)"
