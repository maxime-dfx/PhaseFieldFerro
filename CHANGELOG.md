# Changelog

All notable changes to **PhaseFieldFerro** are documented in this file.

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
