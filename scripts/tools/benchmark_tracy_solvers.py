#!/usr/bin/env python3
"""Run solver combinations under Tracy profiler capture and export timing summaries."""

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def create_config_variant(
    base_config: Path,
    out_dir: Path,
    mesh_n: int = 60,
    total_time: float = 0.03,
    pola_solver: str = "CG",
    pola_prec: str = "DIAGONAL",
    meca_solver: str = "DIRECT",
    meca_prec: str = "DIAGONAL",
    elec_solver: str = "DIRECT",
    elec_prec: str = "DIAGONAL",
    frac_solver: str = "CG",
    frac_prec: str = "DIAGONAL",
    filename: str = "variant.toml",
) -> Path:
    lines = base_config.read_text(encoding="utf-8").splitlines(keepends=True)
    out = []
    current_section = None
    overrides = {
        "polarization": (pola_solver, pola_prec),
        "mechanics": (meca_solver, meca_prec),
        "electrostatics": (elec_solver, elec_prec),
        "fracture": (frac_solver, frac_prec),
    }

    for line in lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            current_section = stripped.strip("[]")

        if stripped.startswith("n_x ="):
            out.append(f"n_x = {mesh_n}\n")
        elif stripped.startswith("n_y ="):
            out.append(f"n_y = {mesh_n}\n")
        elif stripped.startswith("total_time ="):
            out.append(f"total_time = {total_time}\n")
        elif current_section in overrides and stripped.startswith("solver_type ="):
            out.append(f'solver_type = "{overrides[current_section][0]}"\n')
        elif current_section in overrides and stripped.startswith("preconditioner_type ="):
            out.append(f'preconditioner_type = "{overrides[current_section][1]}"\n')
        else:
            out.append(line)

    filepath = out_dir / filename
    filepath.write_text("".join(out), encoding="utf-8")
    return filepath


def run_benchmark_case(
    case_name: str,
    config_path: Path,
    exe_path: Path,
    bench_dir: Path,
    capture_exe: Path,
    csvexport_exe: Path,
) -> dict:
    print(f"\n=== RUNNING BENCHMARK: {case_name} ===")
    trace_file = bench_dir / f"{case_name}.tracy"
    csv_file = bench_dir / f"{case_name}.csv"
    if trace_file.exists():
        trace_file.unlink()

    cap_proc = subprocess.Popen(
        [str(capture_exe), "-o", str(trace_file), "-f"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    time.sleep(0.8)

    env = os.environ.copy()
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    if os.name == "nt":
        ucrt_bin = Path(os.environ.get("MSYS_ROOT", r"C:\msys64")) / "ucrt64" / "bin"
        if ucrt_bin.exists():
            env["PATH"] = f"{ucrt_bin};{env.get('PATH', '')}"

    t0 = time.perf_counter()
    sim_proc = subprocess.run(
        [str(exe_path), str(config_path)],
        cwd=str(exe_path.parent),
        env=env,
        capture_output=True,
        text=True,
    )
    wall_time_s = time.perf_counter() - t0

    try:
        cap_proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        cap_proc.terminate()
        cap_proc.wait()

    success = sim_proc.returncode == 0
    trace_ok = trace_file.exists() and trace_file.stat().st_size > 1000

    zones = {}
    if trace_ok:
        with csv_file.open("w", encoding="utf-8") as f_out:
            subprocess.run([str(csvexport_exe), str(trace_file)], stdout=f_out, check=True)
        with csv_file.open("r", encoding="utf-8") as f_in:
            for row in csv.DictReader(f_in):
                zones[row["name"].strip()] = {
                    "total_ms": float(row["total_ns"]) / 1e6,
                    "counts": int(row["counts"]),
                    "mean_ms": float(row["mean_ns"]) / 1e6,
                    "min_ms": float(row["min_ns"]) / 1e6,
                    "max_ms": float(row["max_ns"]) / 1e6,
                    "total_perc": float(row["total_perc"]),
                }

    print(f"Status: {'SUCCESS' if success else 'FAILED'} (rc={sim_proc.returncode}), Wall: {wall_time_s:.3f}s")
    return {
        "case_name": case_name,
        "success": success,
        "exit_code": sim_proc.returncode,
        "wall_time_s": wall_time_s,
        "trace_file": str(trace_file),
        "csv_file": str(csv_file),
        "zones": zones,
    }


def main() -> None:
    ext = ".exe" if os.name == "nt" else ""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tracy-bin-dir",
        type=Path,
        default=Path(os.environ.get("TRACY_BIN_DIR", os.environ.get("TRACY_DIR", ""))),
        help="Directory containing tracy-capture and tracy-csvexport (or set TRACY_BIN_DIR)",
    )
    parser.add_argument("--exe", type=Path, default=PROJECT_ROOT / "build_tracy" / f"PhaseFieldFerro{ext}")
    parser.add_argument("--base-config", type=Path, default=PROJECT_ROOT / "input" / "config.toml")
    parser.add_argument("--out", type=Path, default=PROJECT_ROOT / "output" / "tracy_benchmarks")
    parser.add_argument("--mesh-n", type=int, default=60)
    parser.add_argument("--total-time", type=float, default=0.03)
    args = parser.parse_args()

    capture_exe = args.tracy_bin_dir / f"tracy-capture{ext}"
    csvexport_exe = args.tracy_bin_dir / f"tracy-csvexport{ext}"
    for p in (args.exe, capture_exe, csvexport_exe):
        if not p.exists():
            print(f"[ERROR] Missing required binary: {p}", file=sys.stderr)
            sys.exit(1)

    args.out.mkdir(parents=True, exist_ok=True)

    benchmarks = [
        {"name": "BASE_MecaDIR_ElecDIR_PolaCG_FracCG",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "MECA_CG_DIAGONAL",
         "pola": ("CG", "DIAGONAL"), "meca": ("CG", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "ELEC_CG_DIAGONAL",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("CG", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "POLA_DIRECT",
         "pola": ("DIRECT", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "FRAC_DIRECT",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("DIRECT", "DIAGONAL")},
        {"name": "ALL_DIRECT",
         "pola": ("DIRECT", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("DIRECT", "DIAGONAL")},
    ]

    results = []
    for b in benchmarks:
        cfg = create_config_variant(
            args.base_config,
            args.out,
            mesh_n=args.mesh_n,
            total_time=args.total_time,
            pola_solver=b["pola"][0],
            pola_prec=b["pola"][1],
            meca_solver=b["meca"][0],
            meca_prec=b["meca"][1],
            elec_solver=b["elec"][0],
            elec_prec=b["elec"][1],
            frac_solver=b["frac"][0],
            frac_prec=b["frac"][1],
            filename=f"config_{b['name']}.toml",
        )
        results.append(run_benchmark_case(b["name"], cfg, args.exe, args.out, capture_exe, csvexport_exe))

    summary_file = args.out / "benchmark_summary.json"
    summary_file.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\n[DONE] Summary written to {summary_file}")


if __name__ == "__main__":
    main()
