#!/usr/bin/env python3
"""Plot macroscopic P_y vs E_y hysteresis loop from exported VTK files."""

import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv


def plot_hysteresis(vtk_dir: str, output_image: str = "hysteresis.png") -> None:
    vtk_files = sorted(glob.glob(os.path.join(vtk_dir, "multiphysics_results*.vtk")))
    if not vtk_files:
        raise FileNotFoundError(f"No multiphysics_results*.vtk files found in {vtk_dir}")

    E_avg = []
    P_avg = []

    print(f"Analyzing {len(vtk_files)} VTK files in {vtk_dir}...")
    for f in vtk_files:
        mesh = pv.read(f)
        P_vectors = mesh.point_data.get("P")
        E_vectors = mesh.point_data.get("E")
        if P_vectors is not None and E_vectors is not None:
            P_avg.append(float(np.mean(P_vectors[:, 1])))
            E_avg.append(float(np.mean(E_vectors[:, 1])))

    plt.figure(figsize=(8, 6))
    plt.plot(E_avg, P_avg, "-o", color="#2E6FDE", linewidth=2, markersize=4)
    plt.axhline(0, color="black", linewidth=1)
    plt.axvline(0, color="black", linewidth=1)
    plt.xlabel(r"Macroscopic Electric Field $\bar{E}_y$", fontsize=12)
    plt.ylabel(r"Macroscopic Polarization $\bar{P}_y$", fontsize=12)
    plt.title("Ferroelectric Hysteresis Loop ($P_y$ vs $E_y$)", fontsize=14)
    plt.grid(True, linestyle="--", alpha=0.7)
    plt.tight_layout()
    plt.savefig(output_image, dpi=300)
    print(f"Plot saved to: {output_image}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vtk_dir", help="Path to directory containing multiphysics_results*.vtk files")
    parser.add_argument("--out", default="hysteresis.png", help="Output PNG path (default: hysteresis.png)")
    args = parser.parse_args()
    plot_hysteresis(args.vtk_dir, args.out)


if __name__ == "__main__":
    main()
