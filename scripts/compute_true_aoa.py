"""
Effective (True) Angle of Attack Evaluator
==========================================
Because unconstrained topology optimization rotates and cambers the solid body
within the computational domain, the geometric chord line deviates from the
nominal freestream wind angle (Wind AoA). This script averages the leading-edge
and trailing-edge vertex clusters (0.5% chord slices) to compute the true
aerodynamic incidence: True_AoA = Wind_AoA - Chord_Inclination.
"""

import math
import os
import re
import sys


def read_wind_aoa(directory: str = ".") -> float:
    """Reads the nominal freestream flow angle (alpha_deg) from the solver config."""
    infile_path = next((os.path.join(directory, f) for f in os.listdir(directory) if f.endswith(".infile_saved")), None)
    if not infile_path:
        infile_path = next((os.path.join(directory, f) for f in os.listdir(directory) if f.endswith(".infile")), None)
    if not infile_path:
        return 0.0

    with open(infile_path, "r", errors="ignore") as f:
        content = f.read()
        m_const = re.search(r"DefineConst\s*=\s*alpha_deg\s*,\s*([-+]?\d*\.?\d+)", content, re.IGNORECASE)
        m_var = re.search(r"alpha_deg\s*=\s*([-+]?\d*\.?\d+)", content, re.IGNORECASE)
        if m_const:
            return float(m_const.group(1))
        if m_var:
            return float(m_var.group(1))
    return 0.0


def compute_true_aoa(airfoil_dat: str) -> float:
    """Computes effective Angle of Attack from normalized airfoil coordinates."""
    points = []
    with open(airfoil_dat, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                try:
                    points.append((float(parts[0]), float(parts[1])))
                except ValueError:
                    continue

    if not points:
        raise ValueError(f"No valid coordinate pairs found in '{airfoil_dat}'.")

    x_min = min(points, key=lambda p: p[0])[0]
    x_max = max(points, key=lambda p: p[0])[0]
    chord_span = x_max - x_min

    # Extract 0.5% chord slices at Leading Edge (LE) and Trailing Edge (TE)
    slice_tol = chord_span * 0.005
    le_cluster = [p for p in points if p[0] <= x_min + slice_tol]
    te_cluster = [p for p in points if p[0] >= x_max - slice_tol]

    if not le_cluster or not te_cluster:
        raise RuntimeError("Insufficient boundary vertices at LE/TE to define chord line.")

    le_x = sum(p[0] for p in le_cluster) / len(le_cluster)
    le_y = sum(p[1] for p in le_cluster) / len(le_cluster)
    te_x = sum(p[0] for p in te_cluster) / len(te_cluster)
    te_y = sum(p[1] for p in te_cluster) / len(te_cluster)

    chord_inclination_deg = math.degrees(math.atan2(te_y - le_y, te_x - le_x))
    wind_aoa_deg = read_wind_aoa(".")
    true_aoa_deg = wind_aoa_deg - chord_inclination_deg

    print("-" * 55)
    print(f"Nominal Wind AoA (Infile):     {wind_aoa_deg:8.3f} deg")
    print(f"Geometric Chord Inclination:   {chord_inclination_deg:8.3f} deg")
    print(f"Effective (True) AoA:          {true_aoa_deg:8.3f} deg")
    print("-" * 55)

    with open("true_aoa.txt", "w") as f_out:
        f_out.write(f"{true_aoa_deg:.4f}")

    return true_aoa_deg


if __name__ == "__main__":
    dat_file = sys.argv[1] if len(sys.argv) > 1 else "airfoil_normalized.dat"
    if not os.path.exists(dat_file):
        print(f"[ERROR] Coordinate file '{dat_file}' not found.")
        sys.exit(1)
    compute_true_aoa(dat_file)
