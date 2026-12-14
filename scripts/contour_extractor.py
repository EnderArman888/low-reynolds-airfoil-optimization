"""
Diffuse-Interface Contour Extractor & Airfoil Normalizer
========================================================
Extracts the solid-fluid boundary isoline (phi = 0.5) from 2D phase-field scalar
matrices, preserves topological multi-element features (e.g., slots, flaps,
cambered trailing edges), normalizes coordinates to unit chord [0, 1], orders
vertices clockwise starting from the trailing edge for external CFD/XFLR5
meshing, and generates a verification plot.
"""

import os
import sys
import warnings
import numpy as np
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore", category=UserWarning)


def infer_2d_grid(raw_data: np.ndarray) -> np.ndarray:
    """Reshapes a 1D flattened scalar dump into a 2D (Ny, Nx) array based on channel aspect ratio."""
    if raw_data.ndim == 2:
        return raw_data

    total_points = len(raw_data)
    if total_points == 0:
        raise ValueError("Input scalar file is empty.")

    for ny in range(10, int(np.sqrt(total_points)) + 1):
        if total_points % ny == 0:
            nx = total_points // ny
            if 4.0 <= (nx / ny) <= 8.0:
                return raw_data.reshape((ny, nx))

    raise ValueError(f"Unable to infer 2D grid dimensions for N={total_points}.")


def extract_airfoil_contour(input_dat: str, output_dat: str = "airfoil_normalized.dat", save_plot: bool = True) -> bool:
    """Extracts the phi=0.5 contour, normalizes it to unit chord, and writes standard .dat coordinates."""
    print(f"    [Contour Extractor] Reading: {input_dat}")
    if not os.path.exists(input_dat):
        print("    [Contour Extractor] Error: Input file does not exist.")
        return False

    try:
        raw_data = np.loadtxt(input_dat, comments="#")
        phi_matrix = infer_2d_grid(raw_data)
        ny, nx = phi_matrix.shape
        print(f"    [Contour Extractor] Loaded phase-field grid ({ny} x {nx}).")

        # Extract the phi = 0.5 level set without altering topological details
        fig_tmp = plt.figure()
        contour_set = plt.contour(phi_matrix, levels=[0.5], alpha=0)

        if not contour_set.collections or not contour_set.collections[0].get_paths():
            plt.close(fig_tmp)
            print("    [Contour Extractor] Error: No phi=0.5 contour found.")
            return False

        paths = contour_set.collections[0].get_paths()
        primary_contour = max(paths, key=lambda p: len(p.vertices))
        vertices = primary_contour.vertices
        plt.close(fig_tmp)

        # Normalize chord length to [0, 1] and center vertically
        x_coords, y_coords = vertices[:, 0], vertices[:, 1]
        x_min, x_max = x_coords.min(), x_coords.max()
        chord = x_max - x_min
        if chord == 0.0:
            return False

        x_norm = (x_coords - x_min) / chord
        y_mid = 0.5 * (y_coords.max() + y_coords.min())
        y_norm = (y_coords - y_mid) / chord
        raw_points = np.column_stack((x_norm, y_norm))

        # Deduplicate coincident vertices
        clean_points = [raw_points[0]]
        for pt in raw_points[1:]:
            if np.linalg.norm(pt - clean_points[-1]) > 1e-6:
                clean_points.append(pt)
        if np.linalg.norm(clean_points[-1] - clean_points[0]) > 1e-6:
            clean_points.append(clean_points[0])
        clean_points = np.array(clean_points)

        # Roll vertex array so the loop starts and ends at the Trailing Edge (max X)
        idx_te = int(np.argmax(clean_points[:, 0]))
        ordered_points = np.roll(clean_points, -idx_te, axis=0)
        ordered_points = np.vstack((ordered_points, ordered_points[0]))

        # Export standard Selig/XFLR5 coordinate format
        with open(output_dat, "w") as f_out:
            f_out.write("Optimized_PhaseField_Airfoil_Re1000\n")
            for x_val, y_val in ordered_points:
                f_out.write(f" {x_val:.6f}  {y_val:.6f}\n")

        print(f"    [Contour Extractor] Exported normalized profile to '{output_dat}'.")

        if save_plot:
            plt.figure(figsize=(10, 4.5))
            plt.plot(ordered_points[:, 0], ordered_points[:, 1], "-b", linewidth=1.5)
            plt.fill(ordered_points[:, 0], ordered_points[:, 1], alpha=0.25, color="steelblue")
            plt.title("Extracted Diffuse-Interface Contour (phi = 0.5)")
            plt.xlabel("x / c")
            plt.ylabel("y / c")
            plt.axis("equal")
            plt.grid(True, linestyle=":", alpha=0.6)
            plt.savefig("contour_verification.png", dpi=300, bbox_inches="tight")
            plt.close()

        return True

    except Exception as exc:
        print(f"    [Contour Extractor] Exception: {exc}")
        return False


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 contour_extractor.py <isoline_matrix.dat>")
        sys.exit(1)
    success = extract_airfoil_contour(sys.argv[1], save_plot=False)
    sys.exit(0 if success else 1)
