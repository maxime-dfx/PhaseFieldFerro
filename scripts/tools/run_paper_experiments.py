#!/usr/bin/env python3
"""Generate configs and submit SLURM job arrays for Abdollahi & Arias (2011) benchmarks."""

import argparse
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]


@dataclass
class Experiment:
    name: str
    fracture_mode: str
    E: float
    freeze_polarization: bool = False

    def get_voltage(self, lx: float) -> float:
        # Abdollahi & Arias (2011), Sec. 3.3: E = -V / L => V = -E * L
        return -self.E * lx


def build_experiment_list() -> list[Experiment]:
    exps = [
        # Section 3.2: Purely mechanical loading
        Experiment("sec3_2_1_mech_permeable", "PERMEABLE", 0.0),
        Experiment("sec3_2_2_mech_impermeable", "IMPERMEABLE", 0.0),
        # Reference single-phase models (frozen polarization)
        Experiment("single_phase_perm", "PERMEABLE", 0.0, True),
        Experiment("single_phase_imp", "IMPERMEABLE", 0.0, True),
    ]
    # Section 3.3: Electromechanical loading
    for e_val in [1e-3, 3e-3, 4e-3, 5e-3, -1e-3, -3e-3, -4e-3, -5e-3]:
        exps.append(Experiment(f"sec3_3_perm_{e_val:g}", "PERMEABLE", e_val))
    for e_val in [1e-3, 2e-3, 4e-3, 5e-3, -1e-3, -2e-3, -4e-3, -5e-3]:
        exps.append(Experiment(f"sec3_3_imp_{e_val:g}", "IMPERMEABLE", e_val))
    return exps


def extract_lx(config_text: str) -> float:
    match = re.search(r"(?m)^\s*L_x\s*=\s*([\-0-9.eE]+)", config_text)
    return float(match.group(1)) if match else 200.0


def generate_config(base_text: str, exp: Experiment, output_dir: Path) -> str:
    text = base_text
    lx = extract_lx(text)

    text, n = re.subn(
        r'(?m)^(\s*OutputDir\s*=\s*")[^"]*(")',
        lambda m: f"{m.group(1)}{output_dir.as_posix()}{m.group(2)}",
        text,
    )
    if n != 1:
        raise RuntimeError(f"Expected 1 OutputDir replacement, got {n}")

    text, n = re.subn(
        r'(?m)^(\s*mode\s*=\s*")[^"]*(")',
        lambda m: f"{m.group(1)}{exp.fracture_mode}{m.group(2)}",
        text,
    )
    if n != 1:
        raise RuntimeError(f"Expected 1 fracture mode replacement, got {n}")

    freeze_state = "true" if exp.freeze_polarization else "false"
    text, n = re.subn(
        r"(?m)^(\s*freeze_polarization\s*=\s*)\w+",
        lambda m: f"{m.group(1)}{freeze_state}",
        text,
    )
    if n != 1:
        raise RuntimeError(f"Expected 1 freeze_polarization replacement, got {n}")

    voltage_str = f"{exp.get_voltage(lx):.10g}"
    blocks = text.split("[[boundary_rule]]")
    replaced = False
    for i in range(1, len(blocks)):
        if (re.search(r'(?m)^\s*field\s*=\s*"phi"', blocks[i])
                and re.search(r'(?m)^\s*edge_name\s*=\s*"right"', blocks[i])):
            new_block, n_sub = re.subn(
                r"(?m)^(\s*val\s*=\s*)([\-0-9.eE]+)",
                lambda m: f"{m.group(1)}{voltage_str}",
                blocks[i],
            )
            if n_sub != 1:
                raise RuntimeError(f"Expected 1 'val =' replacement in right phi block, got {n_sub}")
            blocks[i] = new_block
            replaced = True
            break
    if not replaced:
        raise RuntimeError("Could not find [[boundary_rule]] for field='phi' on edge_name='right'")

    return "[[boundary_rule]]".join(blocks)


def find_default_executable() -> Path:
    candidates = [
        PROJECT_ROOT / "build_pardiso" / "PhaseFieldFerro",
        PROJECT_ROOT / "build" / "PhaseFieldFerro",
        PROJECT_ROOT / "build_pardiso_petsc" / "PhaseFieldFerro",
    ]
    for c in candidates:
        if c.exists():
            return c
    return candidates[0]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=None, help="Path to PhaseFieldFerro executable")
    parser.add_argument("--base-config", type=Path, default=PROJECT_ROOT / "input" / "config.toml")
    parser.add_argument("--out", type=Path, default=PROJECT_ROOT / "paper_experiments_output")
    parser.add_argument("--chunk-size", type=int, default=5, help="Max SLURM array jobs per batch")
    parser.add_argument("--cpus", type=int, default=8, help="CPUs per SLURM task")
    parser.add_argument("--time", default="04:00:00", help="SLURM walltime limit")
    parser.add_argument("--dry-run", action="store_true", help="Generate configs & scripts without calling sbatch")
    args = parser.parse_args()

    exe = (args.exe or find_default_executable()).resolve()
    if not args.dry_run and not exe.exists():
        print(f"[ERROR] Executable not found: {exe}. Build first or pass --exe.", file=sys.stderr)
        sys.exit(1)

    base_text = args.base_config.read_text(encoding="utf-8")
    experiments = build_experiment_list()
    output_root = args.out.resolve()
    slurm_dir = output_root / "slurm"
    output_root.mkdir(parents=True, exist_ok=True)
    slurm_dir.mkdir(parents=True, exist_ok=True)

    exp_dirs = []
    for exp in experiments:
        exp_dir = output_root / exp.name
        exp_dir.mkdir(parents=True, exist_ok=True)
        (exp_dir / "config.toml").write_text(generate_config(base_text, exp, exp_dir), encoding="utf-8")
        exp_dirs.append(exp_dir)
    print(f"Generated {len(experiments)} experiment configurations under {output_root}")

    chunks = [exp_dirs[i:i + args.chunk_size] for i in range(0, len(exp_dirs), args.chunk_size)]
    for i, chunk in enumerate(chunks):
        list_file = slurm_dir / f"experiments_list_chunk{i}.txt"
        list_file.write_text("\n".join(str(d) for d in chunk) + "\n", encoding="utf-8")

        task_script = slurm_dir / f"run_task_chunk{i}.sh"
        task_script.write_text(
            f"""#!/usr/bin/env bash
set -euo pipefail
EXP_DIR=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "{list_file}")
export OMP_NUM_THREADS=${{SLURM_CPUS_PER_TASK:-1}}
export MKL_NUM_THREADS=$OMP_NUM_THREADS
export OPENBLAS_NUM_THREADS=1
cd "$EXP_DIR"
"{exe}" "config.toml" > "run.log" 2>&1
""",
            encoding="utf-8",
        )
        task_script.chmod(0o755)

        sbatch_script = slurm_dir / f"submit_array_chunk{i}.sbatch"
        sbatch_script.write_text(
            f"""#!/usr/bin/env bash
#SBATCH --job-name=Ferro_C{i}
#SBATCH --output={slurm_dir}/slurm_chunk{i}_%A_%a.out
#SBATCH --error={slurm_dir}/slurm_chunk{i}_%A_%a.err
#SBATCH --array=0-{len(chunk) - 1}
#SBATCH --cpus-per-task={args.cpus}
#SBATCH --time={args.time}

bash "{task_script}"
""",
            encoding="utf-8",
        )

        if args.dry_run:
            print(f"[DRY-RUN] Prepared chunk {i + 1}/{len(chunks)}: {sbatch_script}")
        else:
            print(f"Submitting chunk {i + 1}/{len(chunks)} ({len(chunk)} jobs)...")
            subprocess.run(["sbatch", "--wait", str(sbatch_script)], check=True)

    print("Done.")


if __name__ == "__main__":
    main()
