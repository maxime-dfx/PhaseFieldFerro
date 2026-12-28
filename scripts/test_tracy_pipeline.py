import subprocess
import time
import os
import sys

tracy_dir = r"C:\Users\amorvan\Documents\Logiciel\Tracy"
capture_exe = os.path.join(tracy_dir, "tracy-capture.exe")
csvexport_exe = os.path.join(tracy_dir, "tracy-csvexport.exe")
project_dir = r"C:\Users\amorvan\Documents\Code\PhaseFieldFerro-main"
build_dir = os.path.join(project_dir, "build")
exe_path = os.path.join(build_dir, "PhaseFieldFerro.exe")
config_path = os.path.join(project_dir, "input", "test_cg_direct.toml")
trace_file = os.path.join(build_dir, "test_pipeline.tracy")
csv_file = os.path.join(build_dir, "test_pipeline.csv")

# 1. Prepare minimal test config
with open(os.path.join(project_dir, "input", "config.toml"), "r", encoding="utf-8") as f:
    lines = f.readlines()

test_lines = []
for line in lines:
    if line.strip().startswith("total_time"):
        test_lines.append("total_time = 0.03\n")
    elif line.strip().startswith("n_x ="):
        test_lines.append("n_x = 40\n")
    elif line.strip().startswith("n_y ="):
        test_lines.append("n_y = 40\n")
    elif line.strip().startswith("num_grains ="):
        test_lines.append("num_grains = 10\n")
    elif line.strip().startswith("half_width ="):
        test_lines.append("half_width = 5.0\n")
    elif line.strip().startswith("smoothing_length ="):
        test_lines.append("smoothing_length = 5.0\n")
    else:
        test_lines.append(line)

test_config = os.path.join(build_dir, "tracy_smoke_test.toml")
with open(test_config, "w", encoding="utf-8") as f:
    f.writelines(test_lines)

print("[1] Starting tracy-capture...")
cap_proc = subprocess.Popen([capture_exe, "-o", trace_file, "-f"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
time.sleep(1.0)

print("[2] Starting PhaseFieldFerro...")
env = os.environ.copy()
env["PATH"] = r"C:\msys64\mingw64\bin;C:\msys64\usr\bin;" + env.get("PATH", "")
sim_proc = subprocess.run([exe_path, test_config], cwd=build_dir, env=env, capture_output=True, text=True)
print(f"Simulation exit code: {sim_proc.returncode}")

print("[3] Waiting for capture to finish...")
try:
    cap_proc.wait(timeout=10)
except subprocess.TimeoutExpired:
    cap_proc.terminate()
    cap_proc.wait()

print(f"Trace file exists: {os.path.exists(trace_file)} (size: {os.path.getsize(trace_file) if os.path.exists(trace_file) else 0})")

if os.path.exists(trace_file) and os.path.getsize(trace_file) > 0:
    print("[4] Exporting to CSV with tracy-csvexport...")
    with open(csv_file, "w", encoding="utf-8") as out_f:
        subprocess.run([csvexport_exe, trace_file], stdout=out_f, check=True)
    
    print(f"CSV file exists: {os.path.exists(csv_file)}")
    with open(csv_file, "r", encoding="utf-8") as in_f:
        csv_lines = [in_f.readline() for _ in range(25)]
    print("CSV Header & Sample rows:")
    for l in csv_lines:
        print("  " + l.strip())
