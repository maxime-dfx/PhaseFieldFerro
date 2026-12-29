# PhaseFieldFerro

[![CI - Build and Test](https://github.com/maxime-dfx/PhaseFieldFerro/actions/workflows/ci.yml/badge.svg)](https://github.com/maxime-dfx/PhaseFieldFerro/actions/workflows/ci.yml)

**PhaseFieldFerro** (v1.6.0) is a modular C++17 finite element simulation engine for strongly coupled ferroelectric domain evolution and phase-field fracture, based on the thermodynamic framework of Abdollahi & Arias (2011) and extended to polycrystalline microstructures, grain boundaries, and piezocomposites.

## Physics & Capabilities

The solver couples four nonlinear PDE modules inside a staggered Gauss-Seidel / Picard iteration loop (`Algorithm 1` of Abdollahi & Arias, 2011):

- **Polarization (TDGL)**: Time-Dependent Ginzburg-Landau dynamics with Devonshire–Landau free energy (up to 8th order), gradient energy, electrostrictive coupling, and optional clamped/single-phase mode (`freeze_polarization = true`).
- **Mechanics**: Linear elasticity with polarization-induced spontaneous stress, phase-field degradation, and Cauchy / von Mises stress post-processing.
- **Electrostatics**: Gauss's law for the electric potential $\phi$, supporting both electrically **permeable** and **impermeable** crack face formulations.
- **Phase-Field Fracture**: Ambrosio–Tortorelli regularized crack propagation with irreversibility enforcement (`alpha_irreversibility`), smooth or sharp pre-cracks, and spatially varying $G_c$ / $\kappa$.
- **Microstructures & Materials**: Single crystals, Voronoi polycrystals (`Polycrystal`), rotated crystalline tensors (`OrientedMaterial`), dual-band grain boundaries (`GrainBoundary`), and passive polymer/elastic phases (`PolymerElastic`, `PureElastic`).
- **Time Integration**: Fixed-step or adaptive time-stepping with automatic cutback and state rollback (`TimeManager`).

## Repository Layout

```text
PhaseFieldFerro/
├── core/
│   ├── Core/        # SimulationApp, SimulationManager, TimeManager
│   ├── Physics/     # PhysicsManager, SystemAssembler, Equations, Solvers, PostProcessors, SystemMetrics
│   ├── Materials/   # Constitutive models (Ferroelectric, GrainBoundary, PolymerElastic), Voronoi Polycrystal
│   ├── Mesh/        # T3/Q4/T6/Q8 reference elements, Gauss integration, Gmsh I/O
│   ├── IO/          # TOML configuration parser (toml11), VTK & CSV exporters
│   ├── Utils/       # Math utilities, 2D tensor rotations, optional PETSc/Tracy wrappers
│   └── Tests/       # Unit, physics-level (L0–L3), and regression test suite (CTest)
├── input/           # Benchmark configurations (config.toml, hysteresis.toml, composite.toml + composite.msh)
├── scripts/
│   ├── setup/       # Portable CMake configure & HPC environment helpers
│   ├── jobs/        # SLURM job submission, monitoring, and thread/NUMA scaling scripts
│   └── tools/       # Local benchmark runner, diagnostics, hysteresis & scaling plotters
└── third_party/     # Bundled header-only toml11
```

## Dependencies

- **CMake** (>= 3.15), **C++17 compiler** (GCC >= 9, Clang >= 10, MinGW-w64 UCRT64), **Ninja** or Make
- **OpenMP**
- **Eigen3** (>= 3.3)
- **SuiteSparse / CHOLMOD** (default sparse direct Cholesky solver via `Eigen::CholmodSupernodalLLT`)
- **Gmsh SDK** (mesh generation and `.msh` reading)
- **mimalloc** (high-performance allocator)
- *Optional*: **Intel MKL PARDISO LLT** (`-DUSE_PARDISO=ON`, auto-detected via `$MKLROOT` or system `libmkl-dev` — up to **5.9× faster** 80k-DOF factorizations and **1.5×–1.9× faster** full 200×200 runs), **PETSc/Hypre BoomerAMG** (`-DUSE_PETSC=ON`), **Tracy** (`-DENABLE_PROFILING=ON`)

Custom dependency prefixes on HPC clusters can be provided via the `DEPS_ROOT` environment variable or `-DDEPS_ROOT=/path/to/deps` (otherwise standard system paths are used).

## Build & Test

### Linux / WSL2 (Ubuntu / Debian)

```bash
sudo apt-get install -y cmake ninja-build libeigen3-dev libsuitesparse-dev libgmsh-dev libmimalloc-dev libomp-dev

# Standard build (SuiteSparse CHOLMOD)
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure --verbose

# High-performance build with Intel MKL PARDISO LLT (recommended on Intel CPUs)
sudo apt-get install -y libmkl-dev
cmake -B build-pardiso -G Ninja -DCMAKE_BUILD_TYPE=Release -DUSE_PARDISO=ON
cmake --build build-pardiso -j
MKL_NUM_THREADS=4 OMP_NUM_THREADS=4 ctest --test-dir build-pardiso --output-on-failure
```

### Windows (MSYS2 / UCRT64)

Install dependencies in an **MSYS2 UCRT64** shell:

```bash
pacman -S --needed mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja \
    mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-eigen3 \
    mingw-w64-ucrt-x86_64-suitesparse mingw-w64-ucrt-x86_64-gmsh \
    mingw-w64-ucrt-x86_64-mimalloc
```

Then build and test from PowerShell:

```powershell
.\build.ps1 -Test
.\run.ps1 input\config.toml
```

### Selective Test Execution

```bash
ctest --test-dir build -R "Test_Physics" --output-on-failure
ctest --test-dir build -R "Test_Validation" -j4
./build/RunTests --list
./build/RunTests --filter Mechanics
```

## Running Simulations

```bash
# Run default Abdollahi & Arias (2011) 200x200 benchmark configuration
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 ./build/PhaseFieldFerro input/config.toml
```

### Reproducing Abdollahi & Arias (2011) Benchmarks

A local parallel benchmark runner is provided in `scripts/tools/run_abdollahi_2011_local.py`:

```bash
# Fig. 6 (Single-phase, Permeable, Impermeable on 200x200 = 80,000 triangles)
python3 scripts/tools/run_abdollahi_2011_local.py \
    --exe ./build/PhaseFieldFerro \
    --base-config input/config.toml \
    --out ./benchmark_abdollahi2011 \
    --suite fig6 --jobs 3 --omp-threads 4 --save-freq 10

# Specific electromechanical cases (Figs. 13–15)
python3 scripts/tools/run_abdollahi_2011_local.py \
    --exe ./build/PhaseFieldFerro \
    --base-config input/config.toml \
    --out ./benchmark_abdollahi2011 \
    --cases perm_Epos_0.005,perm_Epos_0.01,perm_Eneg_-0.005 \
    --jobs 3 --omp-threads 4 --save-freq 25
```

> **Performance note (OpenMP + BLAS / MKL):** Set `OPENBLAS_NUM_THREADS=1` when running CHOLMOD alongside OpenMP, and set `MKL_NUM_THREADS=$OMP_NUM_THREADS` when running multiple MKL PARDISO jobs in parallel to prevent nested thread oversubscription.

## Build Options

| Option | Default | Description |
| --- | --- | --- |
| `-DCMAKE_BUILD_TYPE=Release` | `Release` | Compiler optimization (`Release`, `Debug`, `RelWithDebInfo`) |
| `-DUSE_PARDISO=ON` | `OFF` | Enable Intel MKL PARDISO multithreaded direct solver |
| `-DUSE_PETSC=ON` | `OFF` | Enable PETSc / Hypre BoomerAMG iterative solver |
| `-DENABLE_PROFILING=ON` | `OFF` | Enable Tracy real-time profiler (`TRACY_DIR` env supported) |

## References

- A. Abdollahi and I. Arias, *Phase-field modeling of the coupled microstructure and fracture evolution in ferroelectric single crystals*, Acta Materialia **59** (2011) 4733–4746.
- A. Abdollahi and I. Arias, *Numerical simulation of intergranular and transgranular crack propagation in ferroelectric polycrystals*, International Journal of Fracture **174** (2012) 3–15.

## License

Copyright © 2026 Zhejiang University. All rights reserved.

Developed by Maxime Defaux during a research internship in the group of Prof. Jie Wang at Zhejiang University (ZJU). See [LICENSE](LICENSE) for full terms.
