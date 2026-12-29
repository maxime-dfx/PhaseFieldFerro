# Changelog

All notable changes to **PhaseFieldFerro** are documented in this file.

## [1.6.0] - 2026-12-29

### Performance & Numerical Solvers
- **Intel MKL PARDISO LLT direct solver (`DirectSolver.h`, `CMakeLists.txt`)**:
  - Upgraded `USE_PARDISO=ON` from indefinite `PardisoLDLT` to SPD Cholesky `Eigen::PardisoLLT` with `iparm[7] = 0` (disabling redundant 2-step iterative refinement on SPD solves), `iparm[1] = 2` (METIS), and `iparm[23] = 1, iparm[24] = 1` (two-level parallel factorization & solve).
  - Added automatic system `libmkl-dev` detection in `CMakeLists.txt` (in addition to `$MKLROOT` on HPC clusters).
  - Cuts 80k-DOF `Mechanics` factorization from `114.5 ms` (CHOLMOD) to `19.3 ms` (**5.9× faster**) and direct solves by **2.85×–3.67×**.
- **Zero-copy OpenMP parallel Conjugate Gradient (`OpenMPDiagonalCGSolver` in `CGSolver.h`, `SolverFactory.h`)**:
  - Exploits symmetric storage ($K = K^T$) to run lock-free parallel CSR SpMV, preconditioned dot products, and AXPY inside a single OpenMP parallel region with pre-allocated scratch buffers (zero heap allocations per solve).
  - Cuts `Fracture` CG solve time by **2.0×**.
- **L3-cache-resident compact CSR mapping & fast RHS-only assembly (`SystemAssembler.h`, `MechanicsEquation.h`, `ElectrostaticsEquation.h`, `PolarizationDofMapper.h`)**:
  - Compacted `csr_mapping` from fixed `16×16` stride (`655 MB` across 4 modules on 80k triangles) to actual element DOF stride (`57.6 MB` — **11.4× less RAM**, L3-cache resident) and cached diagonal CSR indices (`diag_csr_indices`) once on first assembly.
  - Added `compute_element_rhs()` fast path on `MechanicsEquation` and `ElectrostaticsEquation` to skip computing `K_local` during RHS-only Modified Picard iterations (**~2× faster** RHS assembly).
  - Cached non-ferroelectric / grain-boundary BCs once in `PolarizationDofMapper` constructor instead of scanning all elements every Picard iteration.
- **Safeguarded Slaved-Field Anderson Acceleration (`AndersonAccelerator.h`, `PhysicsManager.cpp`, `ConfigTypes.h`, `Datafile.cpp`)**:
  - Added opt-in Type-II Anderson Acceleration (`[simulation] use_anderson`, `anderson_depth`, `anderson_beta`, `anderson_reg`, `anderson_max_jump`) with slaved-field extrapolation of `(ux, uy, phi)`, exact irreversibility projection ($0 \le v \le v_n$), trust-region and residual blow-up safeguards, and automatic reset upon stiffness refactorization.
  - Kept `use_anderson = false` and `lazy_refactor_tol = 0.02` as defaults to preserve exact Algorithm 1 TDGL bifurcation paths on multi-well ferroelectric domain switching; enabling `use_anderson = true` further accelerates single-phase / brittle fracture (~24% faster with fewer non-convergences).
- **Parallel MKL thread hygiene (`scripts/tools/run_abdollahi_2011_local.py`)**: Propagates `MKL_NUM_THREADS` alongside `OMP_NUM_THREADS` to prevent nested thread oversubscription across concurrent runs.

### Repository Hygiene, Portability & CI
- **Windows CI (`UCRT64`) & PowerShell scripts**: Switched `.github/workflows/ci.yml`, `build.ps1`, and `run.ps1` to MSYS2 `UCRT64` (full green Linux + Windows CI) and enforced `OPENBLAS_NUM_THREADS=1`.
- **Codebase & TOML parsing cleanup**:
  - Removed legacy forwarding stub `core/Physics/Core/BoundaryManager.h` and updated includes directly to `Physics/include/Core/BoundaryManager.h`.
  - Fixed default CLI config path (`../input/config.toml`), added `"QUAD4"`/`"Q4"` element type parsing, and added backward-compatible `enable_mechanics` TOML alias alongside `enable_mecanics`.
  - Normalized mixed CRLF/LF line endings across `core/` and added `.gitattributes`.
- **CMake, scripts & inputs cleanup**:
  - Removed all hardcoded personal/cluster paths (`C:/Users/amorvan/...`, `$HOME/Min`, `$HOME/dependances_pour_serveur`, `run_job*`) from `CMakeLists.txt`, `scripts/setup/`, `scripts/jobs/`, and `scripts/tools/`.
  - Removed obsolete/broken cluster scripts (`clean_deps.sh`, `clean_min.sh`, redundant `run*.sh`, personal Tracy smoke-test) and unused legacy inputs (`rectangle.msh`, `rectangle.msh.mesh`, legacy `Niveau0.toml` / `Validation*.toml`).
  - Aligned `README.md` license statement with `LICENSE` (Zhejiang University — All Rights Reserved).

### Verification & Equivalence vs v1.5.0
- Expanded CTest suite to **17 suites (95/95 tests)** with `Test_Solvers_V16` (`test_anderson_accelerator.cpp`) testing `AndersonAccelerator`, `OpenMPDiagonalCGSolver`, `compute_element_rhs` equivalence, and v1.6 TOML parsing — 100% passing on both `CHOLMOD` and `MKL PARDISO`.
- Re-validated all **8 full `200×200` (80,000-triangle) Abdollahi & Arias (2011) benchmarks** against `v1.5.0`:
  - **0 failed solves** across 800 load steps; exact match on $t_{\text{init}}$, $t_{50\%}$, and surface energy curves (**MAE `0.0004% – 0.0183%`** across all 8 cases).
  - Real full-run wall-clock speedup of **1.46× – 1.92×** (at 4 threads; **4.66×** vs pre-v1.5 `SimplicialLDLT`) and **3.27× per active cracking Picard iteration**.

## [1.5.0] - 2026-12-28

### Architecture & Features
- **Modular C++17 codebase reorganization**: Clean separation into `core/{Core,IO,Materials,Mesh,Physics,Tests,Utils}` with bundled `third_party/toml11`, GitHub Actions CI (Linux + Windows MSYS2), `.clang-format`, `.clang-tidy`, and removal of legacy `core/{include,src,librairies,tests}` directories.
- **SuiteSparse CHOLMOD direct solver**: Enabled `Eigen::CholmodSupernodalLLT` under `EIGEN_USE_CHOLMOD` in `DirectSolver.h` for ~3–5× faster sparse symmetric positive-definite solves on 200×200 (80,000-element) meshes without requiring Intel MKL.
- **Polycrystals, grain boundaries & piezocomposites**: Added Voronoi polycrystal microstructure generator (`Polycrystal`), crystal rotation wrappers (`OrientedMaterial`), dual-band grain boundary support (`GrainBoundary`), and passive elastic/polymer matrix models (`PolymerElastic`, `PureElastic`).
- **Adaptive time-stepping with rollback**: Added `TimeManager` cutback/growth logic and snapshot rollback on Picard non-convergence.
- **Clamped / single-phase benchmark mode**: Added `[physics] freeze_polarization = true|false` to reproduce Abdollahi & Arias (2011) single-phase reference fracture curves cleanly without ad-hoc code edits.
- **Local Abdollahi & Arias (2011) validation suite**: Added `scripts/tools/run_abdollahi_2011_local.py` for automated multi-core benchmark execution and figure generation.

### Critical Physics & Numerical Fixes
- **Stress post-processing sign fix (`StressPostProcessor.h`)**: Corrected Cauchy stress evaluation from `C * eps - sigma_0` to `C * eps + sigma_0` (matching the variational assembly `f_int = ∫ B^T (C ε + σ_0) dΩ` where `σ_0 = -q : (p ⊗ p)`). Eliminates spurious nonzero stress on traction-free boundaries and crack faces.
- **Gauss-Seidel staggered coupling (`FractureEquation.h`, `MechanicsEquation.h`, `ElectrostaticsEquation.h`)**: Updated field reads inside the Picard loop to consume the most recent iterates (`Px, Py, ux, uy, phi`) in exact correspondence with Algorithm 1 of Abdollahi & Arias (2011), with automatic fallback to `*_prev` when fields are absent.
- **Fracture matrix refresh (`FractureEquation.h`)**: `needs_matrix_update()` now always returns `true` so the phase-field fracture stiffness matrix updates with the evolving driving force at every Picard iteration.
- **Lazy CHOLMOD refactorization & convergence guard (`MechanicsEquation.h`, `ElectrostaticsEquation.h`, `PhysicsManager.cpp`, `PhysicsConcepts.h`)**:
  - Added lazy refactorization threshold (`max_diff > 0.02`) for `Mechanics` and `Electrostatics` direct solvers.
  - Added `is_matrix_stale()` / `force_next_matrix_update()` guard at Picard convergence with a per-iteration `m_updated_this_iter` flag and `std::max(1e-3, tol_vfield)` threshold, preventing both stale final-step matrices and redundant over-iteration loops.
- **Per-element fracture energy metrics (`SystemMetrics.cpp`)**: Surface energy integration now queries each element's material (`Gc`, `kappa`, including grain-boundary band overrides) rather than assuming uniform `config.material` parameters.
- **Configuration & solver parsing (`Datafile.cpp`, `ConfigTypes.h`)**: Wired missing `[fracture] preconditioner_type` parsing and `[physics] freeze_polarization` parsing.
- **Boundary condition & benchmark script fixes (`input/config.toml`, `scripts/tools/run_paper_experiments.py`)**:
  - Updated `input/config.toml` to the exact Abdollahi & Arias (2011) Fig. 3 boundary conditions (`ux = 0` on top/bottom edges, symmetric split `uy` ramp on left edge, `adaptive_dt = false`, `omega_polarization = 1.0`).
  - Fixed `run_paper_experiments.py` regex for right-edge `phi` Dirichlet potential (`V = -E * L_x`), resolving the zero-electric-field bug in automated sweeps, and fixed `PROJECT_ROOT` path resolution.
- **Build & solver portability (`CMakeLists.txt`, `DirectSolver.h`)**: Added `find_library(MIMALLOC_LIBRARY)` fallback for Ubuntu/CI, `$ENV{TRACY_DIR}` lookup, and disabled noisy PARDISO matrix checker (`iparm[26] = 0`).

### Verification & Tests
- Expanded CTest suite to **16 suites**, including new regression tests for:
  - `StressPostProcessor` exact zero stress at spontaneous strain (`test_mechanics_equation.cpp`)
  - `is_matrix_stale()` non-looping guard after forced refactorization (`test_mechanics_equation.cpp`)
  - `FractureEquation::needs_matrix_update()` always returning `true` (`test_fracture_equation.cpp`)
  - `freeze_polarization` and `fracture.preconditioner_type` TOML parsing (`test_datafile.cpp`)
  - End-to-end frozen polarization invariance (`test_simulation_manager.cpp`)
- Validated on 200×200 (80,000-triangle) Abdollahi & Arias (2011) mechanical and electromechanical fracture benchmarks (permeable and impermeable crack faces, stress-induced 90° domain toughening, detwinning, and 180° polarity reversal).

## [1.0.0] - 2026-08-26

- Initial release from the Zhejiang University summer 2026 research internship: 2D coupled ferroelectric phase-field fracture FEM solver implementing Abdollahi & Arias (2011).
