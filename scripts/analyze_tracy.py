import json
import os

summary_file = r"C:\Users\amorvan\Documents\Code\PhaseFieldFerro-main\output\tracy_benchmarks\benchmark_summary.json"
with open(summary_file, "r") as f:
    data = json.load(f)

print("=" * 110)
print(f"{'Case Name':<34} | {'Wall (s)':<8} | {'Picard':<6} | {'Meca Solve':<11} | {'Elec Solve':<11} | {'Pola Solve':<11} | {'Frac Solve':<11}")
print("=" * 110)

for d in data:
    name = d["case_name"]
    wall = d["wall_time_s"]
    zones = d["zones"]
    picard = zones.get("Picard_Iteration", {})
    cnt = picard.get("counts", 0)
    
    def get_time(mod):
        app = zones.get(f"{mod}::Solve_Apply", {}).get("total_ms", 0)
        comp = zones.get(f"{mod}::Solve_Compute", {}).get("total_ms", 0)
        return app + comp
        
    meca = get_time("Mechanics")
    elec = get_time("Electrostatics")
    pola = get_time("Polarization")
    frac = get_time("Fracture")
    
    print(f"{name:<34} | {wall:8.2f} | {cnt:6d} | {meca:8.1f} ms | {elec:8.1f} ms | {pola:8.1f} ms | {frac:8.1f} ms")

print("\n" + "=" * 110)
print("DETAIL PAR PHYSIQUE : COMPUTE (FACTORISATION / PRÉCOND) VS APPLY (RÉSOLUTION)")
print("=" * 110)

for d in data:
    name = d["case_name"]
    zones = d["zones"]
    print(f"\n--- {name} (Wall: {d['wall_time_s']:.2f}s) ---")
    for mod in ["Mechanics", "Electrostatics", "Polarization", "Fracture"]:
        app = zones.get(f"{mod}::Solve_Apply", {})
        comp = zones.get(f"{mod}::Solve_Compute", {})
        total = app.get("total_ms", 0) + comp.get("total_ms", 0)
        mean_app = app.get("mean_ms", 0)
        print(f"  {mod:<15}: Total = {total:8.2f} ms | Compute = {comp.get('total_ms', 0):8.2f} ms | Apply = {app.get('total_ms', 0):8.2f} ms (Mean Apply: {mean_app:.3f} ms)")
