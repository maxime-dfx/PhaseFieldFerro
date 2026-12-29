#!/usr/bin/env python3
"""Local parallel runner and plotter for Abdollahi & Arias (2011) benchmark validation."""
import argparse
import csv
import os
import re
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


@dataclass
class Experiment:
    name: str
    suite: str
    fracture_mode: str
    E: float
    freeze_polarization: bool = False

    def get_voltage(self, lx: float) -> float:
        # Abdollahi & Arias (2011), Sec. 3.3: E = -V / L => V = -E * L
        return -self.E * lx


def all_experiments() -> list[Experiment]:
    exps = [
        # Fig. 6 — Purely mechanical loading (Sec. 3.2)
        Experiment("single_phase_perm", "fig6", "PERMEABLE", 0.0, freeze_polarization=True),
        Experiment("mech_permeable", "fig6", "PERMEABLE", 0.0, freeze_polarization=False),
        Experiment("mech_impermeable", "fig6", "IMPERMEABLE", 0.0, freeze_polarization=False),
    ]
    # Fig. 14a — Permeable, positive E (plus strong detwinning check E=1e-2)
    for e_val in [1e-3, 3e-3, 4e-3, 5e-3]:
        exps.append(Experiment(f"perm_Epos_{e_val:g}", "perm_pos", "PERMEABLE", e_val))
    exps.append(Experiment("perm_Epos_0.01", "extra", "PERMEABLE", 1e-2))
    # Fig. 14b — Permeable, negative E
    for e_val in [-1e-3, -3e-3, -4e-3, -5e-3]:
        exps.append(Experiment(f"perm_Eneg_{e_val:g}", "perm_neg", "PERMEABLE", e_val))
    # Fig. 15a — Impermeable, positive E
    for e_val in [1e-3, 2e-3, 4e-3, 5e-3]:
        exps.append(Experiment(f"imp_Epos_{e_val:g}", "imp_pos", "IMPERMEABLE", e_val))
    # Fig. 15b — Impermeable, negative E
    for e_val in [-1e-3, -2e-3, -4e-3, -5e-3]:
        exps.append(Experiment(f"imp_Eneg_{e_val:g}", "imp_neg", "IMPERMEABLE", e_val))
    return exps


def generate_config(base_text: str, exp: Experiment, output_dir: Path, save_freq: int, nx: int | None = None) -> str:
    text = base_text
    m_lx = re.search(r'(?m)^\s*L_x\s*=\s*([\-0-9.eE]+)', text)
    lx = float(m_lx.group(1)) if m_lx else 200.0

    text, n = re.subn(
        r'(?m)^(\s*OutputDir\s*=\s*")[^"]*(")',
        lambda m: f"{m.group(1)}{output_dir.as_posix()}{m.group(2)}",
        text,
    )
    assert n == 1, f"OutputDir replacement count = {n}"

    text, n = re.subn(
        r'(?m)^(\s*save_frequency\s*=\s*)\d+',
        lambda m: f"{m.group(1)}{save_freq}",
        text,
    )
    assert n == 1, f"save_frequency replacement count = {n}"

    if nx is not None:
        text = re.sub(r'(?m)^(\s*n_x\s*=\s*)\d+', lambda m: f"{m.group(1)}{nx}", text)
        text = re.sub(r'(?m)^(\s*n_y\s*=\s*)\d+', lambda m: f"{m.group(1)}{nx}", text)

    text, n = re.subn(
        r'(?m)^(\s*mode\s*=\s*")[^"]*(")',
        lambda m: f"{m.group(1)}{exp.fracture_mode}{m.group(2)}",
        text,
    )
    assert n == 1, f"fracture mode replacement count = {n}"

    freeze_state = "true" if exp.freeze_polarization else "false"
    text, n = re.subn(
        r'(?m)^(\s*freeze_polarization\s*=\s*)\w+',
        lambda m: f"{m.group(1)}{freeze_state}",
        text,
    )
    assert n == 1, f"freeze_polarization replacement count = {n}"

    voltage = exp.get_voltage(lx)
    voltage_str = f"{voltage:.10g}"
    blocks = text.split("[[boundary_rule]]")
    replaced = False
    for i in range(1, len(blocks)):
        if (re.search(r'(?m)^\s*field\s*=\s*"phi"', blocks[i])
                and re.search(r'(?m)^\s*edge_name\s*=\s*"right"', blocks[i])):
            blocks[i], n_sub = re.subn(
                r'(?m)^(\s*val\s*=\s*)([\-0-9.eE]+)',
                lambda m: f"{m.group(1)}{voltage_str}",
                blocks[i],
            )
            assert n_sub == 1, f"right phi val replacement count = {n_sub}"
            replaced = True
            break
    if not replaced:
        raise RuntimeError("Failed to find right phi boundary_rule block in base config")

    return "[[boundary_rule]]".join(blocks)


def find_latest_energies_csv(exp_dir: Path) -> Path | None:
    candidates = sorted(exp_dir.glob("run_*/energies_final.csv"), key=lambda p: p.stat().st_mtime, reverse=True)
    if candidates:
        return candidates[0]
    candidates = sorted(exp_dir.glob("run_*/energies.csv"), key=lambda p: p.stat().st_mtime, reverse=True)
    return candidates[0] if candidates else None


def run_one(args_tuple):
    exp, base_text, out_root, exe_path, save_freq, nx, omp_threads = args_tuple
    exp_dir = out_root / exp.name
    exp_dir.mkdir(parents=True, exist_ok=True)
    # Remove previous run_* dirs so latest is unambiguous
    for old in exp_dir.glob("run_*"):
        import shutil
        shutil.rmtree(old, ignore_errors=True)

    cfg_text = generate_config(base_text, exp, exp_dir, save_freq, nx=nx)
    cfg_path = exp_dir / "config.toml"
    cfg_path.write_text(cfg_text, encoding="utf-8")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    env["MKL_NUM_THREADS"] = str(omp_threads)
    env["OPENBLAS_NUM_THREADS"] = "1"

    t0 = time.perf_counter()
    log_path = exp_dir / "run.log"
    with log_path.open("w", encoding="utf-8") as logf:
        proc = subprocess.run([str(exe_path), str(cfg_path)], cwd=str(exp_dir), env=env,
                              stdout=logf, stderr=subprocess.STDOUT)
    dt_s = time.perf_counter() - t0
    csv_path = find_latest_energies_csv(exp_dir)
    return exp.name, proc.returncode, dt_s, str(csv_path) if csv_path else ""


def load_surface_curve(csv_path: Path):
    times, surfs, vmins = [], [], []
    with csv_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            times.append(float(row["Time"]))
            surfs.append(float(row["Surface"]))
            vmins.append(float(row["Vmin"]))
    return times, surfs, vmins


def plot_results(out_root: Path):
    plots_dir = out_root / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    def get_curve(name):
        p = find_latest_energies_csv(out_root / name)
        return load_surface_curve(p) if p else None

    # Fig. 6
    c_sp = get_curve("single_phase_perm")
    c_mp = get_curve("mech_permeable")
    c_mi = get_curve("mech_impermeable")
    if any([c_sp, c_mp, c_mi]):
        fig, ax = plt.subplots(figsize=(6.5, 4.5), dpi=160)
        if c_sp:
            ax.plot(c_sp[0], c_sp[1], "r--", lw=1.6, label="Single-phase")
        if c_mp:
            ax.plot(c_mp[0], c_mp[1], "k-", lw=1.6, label="Multi-phase (Permeable)")
        if c_mi:
            ax.plot(c_mi[0], c_mi[1], "b-.", lw=1.6, label="Multi-phase (Impermeable)")
        ax.set_xlabel("Load Step (pseudo-time $t$)")
        ax.set_ylabel("Normalized Surface Energy $T_2$")
        ax.set_title("Fig. 6 — Purely Mechanical Loading (Abdollahi & Arias 2011)")
        ax.set_xlim(0, 3.0)
        ax.set_ylim(0, 1000)
        ax.grid(True, alpha=0.3)
        ax.legend()
        fig.tight_layout()
        fig.savefig(plots_dir / "fig6_mechanical.png")
        plt.close(fig)

    # Helper for Fig. 14 / 15
    specs = [
        ("fig14a_perm_pos.png", "Fig. 14a — Permeable crack, positive E",
         [("mech_permeable", "E = 0", "g-"),
          ("perm_Epos_0.001", "E = 1e-3", "r-"),
          ("perm_Epos_0.003", "E = 3e-3", "k--"),
          ("perm_Epos_0.004", "E = 4e-3", "k-o"),
          ("perm_Epos_0.005", "E = 5e-3", "b-"),
          ("perm_Epos_0.01", "E = 1e-2", "m-."),
          ("single_phase_perm", "Single-phase", "r--")]),
        ("fig14b_perm_neg.png", "Fig. 14b — Permeable crack, negative E",
         [("mech_permeable", "E = 0", "g-"),
          ("perm_Eneg_-0.001", "E = -1e-3", "r-"),
          ("perm_Eneg_-0.003", "E = -3e-3", "k--"),
          ("perm_Eneg_-0.004", "E = -4e-3", "k-o"),
          ("perm_Eneg_-0.005", "E = -5e-3", "b-"),
          ("single_phase_perm", "Single-phase", "r--")]),
        ("fig15a_imp_pos.png", "Fig. 15a — Impermeable crack, positive E",
         [("mech_impermeable", "E = 0", "g-"),
          ("imp_Epos_0.001", "E = 1e-3", "r-"),
          ("imp_Epos_0.002", "E = 2e-3", "k--"),
          ("imp_Epos_0.004", "E = 4e-3", "k-o"),
          ("imp_Epos_0.005", "E = 5e-3", "b-"),
          ("single_phase_perm", "Single-phase", "r--")]),
        ("fig15b_imp_neg.png", "Fig. 15b — Impermeable crack, negative E",
         [("mech_impermeable", "E = 0", "g-"),
          ("imp_Eneg_-0.001", "E = -1e-3", "r-"),
          ("imp_Eneg_-0.002", "E = -2e-3", "k--"),
          ("imp_Eneg_-0.004", "E = -4e-3", "k-o"),
          ("imp_Eneg_-0.005", "E = -5e-3", "b-"),
          ("single_phase_perm", "Single-phase", "r--")]),
    ]
    for fname, title, items in specs:
        loaded = [(label, style, get_curve(name)) for name, label, style in items]
        if sum(1 for _, _, c in loaded if c is not None) < 2:
            continue
        fig, ax = plt.subplots(figsize=(6.5, 4.5), dpi=160)
        for label, style, c in loaded:
            if c is None:
                continue
            kw = {"lw": 1.5, "label": label}
            if "o" in style:
                kw["markevery"] = 5
                kw["ms"] = 3.5
            ax.plot(c[0], c[1], style, **kw)
        ax.set_xlabel("Load Step (pseudo-time $t$)")
        ax.set_ylabel("Normalized Surface Energy $T_2$")
        ax.set_title(title)
        ax.set_xlim(0, 3.0)
        ax.set_ylim(0, 1000)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(plots_dir / fname)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--base-config", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--suite", default="fig6",
                        choices=["fig6", "perm_pos", "perm_neg", "imp_pos", "imp_neg", "perm", "imp", "all"])
    parser.add_argument("--cases", type=str, default=None,
                        help="Comma-separated list of specific case names (overrides --suite)")
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--omp-threads", type=int, default=4)
    parser.add_argument("--save-freq", type=int, default=100)
    parser.add_argument("--nx", type=int, default=None)
    args = parser.parse_args()

    base_text = args.base_config.read_text(encoding="utf-8")
    exps = all_experiments()
    if args.cases:
        wanted = [c.strip() for c in args.cases.split(",") if c.strip()]
        by_name = {e.name: e for e in exps}
        unknown = [c for c in wanted if c not in by_name]
        if unknown:
            raise ValueError(f"Unknown case(s): {unknown}. Available: {sorted(by_name)}")
        selected = [by_name[c] for c in wanted]
    elif args.suite == "perm":
        selected = [e for e in exps if e.suite in ("fig6", "perm_pos", "perm_neg")]
    elif args.suite == "imp":
        selected = [e for e in exps if e.suite in ("fig6", "imp_pos", "imp_neg")]
    elif args.suite != "all":
        selected = [e for e in exps if e.suite == args.suite]
    else:
        selected = [e for e in exps if e.suite != "extra"]

    args.out.mkdir(parents=True, exist_ok=True)
    tasks = [(e, base_text, args.out, args.exe, args.save_freq, args.nx, args.omp_threads) for e in selected]
    print(f"Launching {len(tasks)} runs (jobs={args.jobs}, OMP_NUM_THREADS={args.omp_threads}, nx={args.nx or 'config'})...")

    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futs = [pool.submit(run_one, t) for t in tasks]
        for fut in as_completed(futs):
            name, rc, dt_s, csv_p = fut.result()
            summary = ""
            if csv_p:
                ts, surfs, vmins = load_surface_curve(Path(csv_p))
                t_fail = next((t for t, s in zip(ts, surfs) if s >= 500.0), None)
                t_init = next((t for t, vm in zip(ts, vmins) if vm <= 0.02), None)
                summary = f" | t_init={t_init} | t_half={t_fail} | S_end={surfs[-1]:.1f}"
            print(f"  [{name:<20}] rc={rc} time={dt_s:6.1f}s{summary}", flush=True)

    plot_results(args.out)
    print(f"Plots saved to {args.out / 'plots'}")


if __name__ == "__main__":
    main()
