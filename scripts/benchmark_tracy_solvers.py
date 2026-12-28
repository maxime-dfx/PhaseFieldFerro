import subprocess
import time
import os
import sys
import csv
import json

TRACY_DIR = r"C:\Users\amorvan\Documents\Logiciel\Tracy"
CAPTURE_EXE = os.path.join(TRACY_DIR, "tracy-capture.exe")
CSVEXPORT_EXE = os.path.join(TRACY_DIR, "tracy-csvexport.exe")

PROJECT_DIR = r"C:\Users\amorvan\Documents\Code\PhaseFieldFerro-main"
BUILD_DIR = os.path.join(PROJECT_DIR, "build")
EXE_PATH = os.path.join(BUILD_DIR, "PhaseFieldFerro.exe")
BENCH_DIR = os.path.join(PROJECT_DIR, "output", "tracy_benchmarks")
os.makedirs(BENCH_DIR, exist_ok=True)

BASE_CONFIG = os.path.join(PROJECT_DIR, "input", "config.toml")

def load_base_config_lines():
    with open(BASE_CONFIG, "r", encoding="utf-8") as f:
        return f.readlines()

def create_config_variant(mesh_n=60, total_time=0.03,
                          pola_solver="CG", pola_prec="DIAGONAL",
                          meca_solver="DIRECT", meca_prec="DIAGONAL",
                          elec_solver="DIRECT", elec_prec="DIAGONAL",
                          frac_solver="CG", frac_prec="DIAGONAL",
                          filename="variant.toml"):
    lines = load_base_config_lines()
    out = []
    current_section = None
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("[") and stripped.endswith("]"):
            current_section = stripped.strip("[]")
        
        # Override mesh & simulation for fast benchmark
        if stripped.startswith("n_x ="):
            out.append(f"n_x = {mesh_n}\n")
        elif stripped.startswith("n_y ="):
            out.append(f"n_y = {mesh_n}\n")
        elif stripped.startswith("total_time ="):
            out.append(f"total_time = {total_time}\n")
        elif stripped.startswith("num_grains ="):
            out.append(f"num_grains = 20\n")
        elif stripped.startswith("half_width ="):
            out.append(f"half_width = 3.5\n")
        elif stripped.startswith("smoothing_length ="):
            out.append(f"smoothing_length = 3.5\n")
        elif current_section == "polarization" and stripped.startswith("solver_type ="):
            out.append(f'solver_type = "{pola_solver}"\n')
        elif current_section == "polarization" and stripped.startswith("preconditioner_type ="):
            out.append(f'preconditioner_type = "{pola_prec}"\n')
        elif current_section == "mechanics" and stripped.startswith("solver_type ="):
            out.append(f'solver_type = "{meca_solver}"\n')
        elif current_section == "mechanics" and stripped.startswith("preconditioner_type ="):
            out.append(f'preconditioner_type = "{meca_prec}"\n')
        elif current_section == "electrostatics" and stripped.startswith("solver_type ="):
            out.append(f'solver_type = "{elec_solver}"\n')
        elif current_section == "electrostatics" and stripped.startswith("preconditioner_type ="):
            out.append(f'preconditioner_type = "{elec_prec}"\n')
        elif current_section == "fracture" and stripped.startswith("solver_type ="):
            out.append(f'solver_type = "{frac_solver}"\n')
        elif current_section == "fracture" and stripped.startswith("preconditioner_type ="):
            out.append(f'preconditioner_type = "{frac_prec}"\n')
        else:
            out.append(line)
            
    filepath = os.path.join(BENCH_DIR, filename)
    with open(filepath, "w", encoding="utf-8") as f:
        f.writelines(out)
    return filepath

def run_benchmark_case(case_name, config_path):
    print(f"\n=======================================================")
    print(f" >>> RUNNING BENCHMARK: {case_name}")
    print(f"=======================================================")
    
    trace_file = os.path.join(BENCH_DIR, f"{case_name}.tracy")
    csv_file = os.path.join(BENCH_DIR, f"{case_name}.csv")
    
    if os.path.exists(trace_file):
        os.remove(trace_file)
        
    cap_proc = subprocess.Popen([CAPTURE_EXE, "-o", trace_file, "-f"],
                                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    time.sleep(0.8)
    
    env = os.environ.copy()
    env["PATH"] = r"C:\msys64\mingw64\bin;C:\msys64\usr\bin;" + env.get("PATH", "")
    
    t0 = time.perf_counter()
    sim_proc = subprocess.run([EXE_PATH, config_path], cwd=BUILD_DIR, env=env,
                              capture_output=True, text=True)
    t1 = time.perf_counter()
    wall_time_s = t1 - t0
    
    try:
        cap_proc.wait(timeout=10)
    except subprocess.TimeoutExpired:
        cap_proc.terminate()
        cap_proc.wait()
        
    success = (sim_proc.returncode == 0)
    trace_ok = os.path.exists(trace_file) and (os.path.getsize(trace_file) > 1000)
    
    zones = {}
    if trace_ok:
        with open(csv_file, "w", encoding="utf-8") as f_out:
            subprocess.run([CSVEXPORT_EXE, trace_file], stdout=f_out, check=True)
            
        with open(csv_file, "r", encoding="utf-8") as f_in:
            reader = csv.DictReader(f_in)
            for row in reader:
                name = row["name"].strip()
                zones[name] = {
                    "total_ms": float(row["total_ns"]) / 1e6,
                    "counts": int(row["counts"]),
                    "mean_ms": float(row["mean_ns"]) / 1e6,
                    "min_ms": float(row["min_ns"]) / 1e6,
                    "max_ms": float(row["max_ns"]) / 1e6,
                    "total_perc": float(row["total_perc"])
                }
                
    result = {
        "case_name": case_name,
        "success": success,
        "exit_code": sim_proc.returncode,
        "wall_time_s": wall_time_s,
        "trace_file": trace_file,
        "csv_file": csv_file,
        "zones": zones
    }
    
    print(f"Status: {'SUCCESS' if success else 'FAILED'} (Exit code: {sim_proc.returncode})")
    print(f"Wall time: {wall_time_s:.3f} s")
    if "Picard_Iteration" in zones:
        print(f"Picard iterations: {zones['Picard_Iteration']['counts']} (Total Picard: {zones['Picard_Iteration']['total_ms']:.1f} ms)")
    
    for mod in ["Mechanics", "Electrostatics", "Polarization", "Fracture"]:
        apply_zone = f"{mod}::Solve_Apply"
        comp_zone = f"{mod}::Solve_Compute"
        t_ms = 0.0
        if apply_zone in zones: t_ms += zones[apply_zone]["total_ms"]
        if comp_zone in zones: t_ms += zones[comp_zone]["total_ms"]
        if t_ms > 0:
            print(f"  - {mod:<14} solve time: {t_ms:8.2f} ms ({zones.get(apply_zone, {}).get('counts', 0)} calls, mean: {zones.get(apply_zone, {}).get('mean_ms', 0):.3f} ms)")
            
    return result

def main():
    benchmarks = [
        # --- 1. Baseline demandee par l'utilisateur ---
        {"name": "BASE_MecaDIR_ElecDIR_PolaCG_FracCG",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},

        # --- 2. Comparaisons MECANIQUE ---
        {"name": "MECA_CG_DIAGONAL",
         "pola": ("CG", "DIAGONAL"), "meca": ("CG", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "MECA_CG_ILUT",
         "pola": ("CG", "DIAGONAL"), "meca": ("CG", "ILUT"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},

        # --- 3. Comparaisons ELECTROSTATIQUE ---
        {"name": "ELEC_CG_DIAGONAL",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("CG", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "ELEC_CG_ILUT",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("CG", "ILUT"), "frac": ("CG", "DIAGONAL")},

        # --- 4. Comparaisons POLARISATION ---
        {"name": "POLA_DIRECT",
         "pola": ("DIRECT", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "POLA_CG_ILUT",
         "pola": ("CG", "ILUT"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},
        {"name": "POLA_BICGSTAB_DIAGONAL",
         "pola": ("BICGSTAB", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "DIAGONAL")},

        # --- 5. Comparaisons FRACTURE ---
        {"name": "FRAC_DIRECT",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("DIRECT", "DIAGONAL")},
        {"name": "FRAC_CG_ILUT",
         "pola": ("CG", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("CG", "ILUT")},
         
        # --- 6. Configuration FULL DIRECT ---
        {"name": "ALL_DIRECT",
         "pola": ("DIRECT", "DIAGONAL"), "meca": ("DIRECT", "DIAGONAL"), "elec": ("DIRECT", "DIAGONAL"), "frac": ("DIRECT", "DIAGONAL")},
    ]
    
    results = []
    for b in benchmarks:
        cfg = create_config_variant(
            mesh_n=60, total_time=0.03,
            pola_solver=b["pola"][0], pola_prec=b["pola"][1],
            meca_solver=b["meca"][0], meca_prec=b["meca"][1],
            elec_solver=b["elec"][0], elec_prec=b["elec"][1],
            frac_solver=b["frac"][0], frac_prec=b["frac"][1],
            filename=f"config_{b['name']}.toml"
        )
        res = run_benchmark_case(b["name"], cfg)
        results.append(res)
        
    summary_file = os.path.join(BENCH_DIR, "benchmark_summary.json")
    with open(summary_file, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\n[DONE] Summary written to {summary_file}")

if __name__ == "__main__":
    main()
