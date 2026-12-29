#!/usr/bin/env python3
"""Summarize solver timings from a benchmark_summary.json produced by benchmark_tracy_solvers.py."""

import argparse
import json
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "summary_file",
        nargs="?",
        type=Path,
        default=PROJECT_ROOT / "output" / "tracy_benchmarks" / "benchmark_summary.json",
        help="Path to benchmark_summary.json",
    )
    args = parser.parse_args()

    with args.summary_file.open("r", encoding="utf-8") as f:
        data = json.load(f)

    print("=" * 110)
    print(
        f"{'Case Name':<34} | {'Wall (s)':<8} | {'Picard':<6} | "
        f"{'Meca Solve':<11} | {'Elec Solve':<11} | {'Pola Solve':<11} | {'Frac Solve':<11}"
    )
    print("=" * 110)

    for d in data:
        name = d["case_name"]
        wall = d["wall_time_s"]
        zones = d["zones"]
        cnt = zones.get("Picard_Iteration", {}).get("counts", 0)

        def get_time(mod: str) -> float:
            app = zones.get(f"{mod}::Solve_Apply", {}).get("total_ms", 0.0)
            comp = zones.get(f"{mod}::Solve_Compute", {}).get("total_ms", 0.0)
            return app + comp

        print(
            f"{name:<34} | {wall:8.2f} | {cnt:6d} | "
            f"{get_time('Mechanics'):8.1f} ms | {get_time('Electrostatics'):8.1f} ms | "
            f"{get_time('Polarization'):8.1f} ms | {get_time('Fracture'):8.1f} ms"
        )

    print("\n" + "=" * 110)
    print("PER-MODULE BREAKDOWN: COMPUTE (FACTORIZATION / PRECOND) VS APPLY (SOLVE)")
    print("=" * 110)

    for d in data:
        zones = d["zones"]
        print(f"\n--- {d['case_name']} (Wall: {d['wall_time_s']:.2f}s) ---")
        for mod in ["Mechanics", "Electrostatics", "Polarization", "Fracture"]:
            app = zones.get(f"{mod}::Solve_Apply", {})
            comp = zones.get(f"{mod}::Solve_Compute", {})
            total = app.get("total_ms", 0.0) + comp.get("total_ms", 0.0)
            print(
                f"  {mod:<15}: Total = {total:8.2f} ms | "
                f"Compute = {comp.get('total_ms', 0.0):8.2f} ms | "
                f"Apply = {app.get('total_ms', 0.0):8.2f} ms (Mean Apply: {app.get('mean_ms', 0.0):.3f} ms)"
            )


if __name__ == "__main__":
    main()
