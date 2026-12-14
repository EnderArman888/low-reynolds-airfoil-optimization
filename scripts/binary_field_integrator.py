"""
Binary Phase-Field & Pressure Integrator (Legacy Simulation Recovery)
=====================================================================
Parses raw binary scalar dumps (.phi_Fluid.p3s and .fluiddynamics_pressure.p3s)
for early benchmark runs that lacked inline CSV aerodynamic telemetry.
Automatically detects floating-point precision (float32/float64), byte header
offsets, and ghost-cell padding, then integrates hydrodynamic pressure forces
across the diffuse interface (F = int p * grad(phi) dV) across all saved frames.
"""

import os
import re
import numpy as np
import pandas as pd


def parse_grid_from_infile(infile_path: str):
    """Extracts grid dimensions (Nx, Ny) and spatial resolution (dx, dy) from solver config."""
    try:
        with open(infile_path, "r", errors="ignore") as f:
            text = f.read()

        m_len = re.search(r"DefineConst\s*=\s*length\s*,\s*([\d\.]+)", text)
        m_hei = re.search(r"DefineConst\s*=\s*height\s*,\s*([\d\.]+)", text)
        m_ref = re.search(r"DefineConst\s*=\s*refinement\s*,\s*([\d\.]+)", text)

        if m_len and m_hei and m_ref:
            refinement = float(m_ref.group(1))
            nx = int(float(m_len.group(1)) * refinement)
            ny = int(float(m_hei.group(1)) * refinement)
            dx = 1.0 / refinement
            dy = 1.0 / refinement
            return nx, ny, dx, dy
    except Exception:
        pass
    return None, None, None, None


def detect_binary_layout(phi_path: str, nx: int, ny: int):
    """
    Infers binary dtype (float32/float64), byte offset, and block size (with or without
    ghost-cell layers) by locating contiguous blocks bounded within [0, 1].
    """
    candidate_sizes = [
        (nx + 2) * (ny + 2),       # 2D grid with 1-cell ghost layer
        nx * ny,                   # 2D interior grid
        (nx + 2) * (ny + 2) * 3,   # Quasi-2D slab (Nz=1 with ghost layer)
        nx * ny * 3,               # Quasi-2D slab without ghost layer
    ]

    file_size = os.path.getsize(phi_path)

    for dtype in (np.float64, np.float32):
        item_size = np.dtype(dtype).itemsize
        for offset in range(0, item_size, 4):
            try:
                count = (file_size - offset) // item_size
                data = np.fromfile(phi_path, dtype=dtype, count=count, offset=offset)
            except Exception:
                continue

            if len(data) == 0:
                continue

            valid_bounds = (data >= -0.1) & (data <= 1.1)

            for block_size in candidate_sizes:
                if len(data) < block_size:
                    continue

                max_start = len(data) - block_size
                min_start = max(0, max_start - 100000)

                for i in range(max_start, min_start - 1, -1):
                    if valid_bounds[i] and valid_bounds[i + block_size - 1]:
                        if np.all(valid_bounds[i : i + block_size]):
                            block = data[i : i + block_size]
                            if np.max(block) > 0.5 and np.min(block) < 0.5:
                                return dtype, offset, block_size

    return None, None, None


def reshape_interior_2d(block: np.ndarray, block_size: int, nx: int, ny: int) -> np.ndarray:
    """Strips ghost-cell halos and returns a clean (Ny, Nx) 2D array."""
    if block_size == (nx + 2) * (ny + 2):
        return block.reshape((ny + 2, nx + 2))[1:-1, 1:-1]
    if block_size == nx * ny:
        return block.reshape((ny, nx))
    if block_size == (nx + 2) * (ny + 2) * 3:
        return block.reshape((3, ny + 2, nx + 2))[1, 1:-1, 1:-1]
    if block_size == nx * ny * 3:
        return block.reshape((3, ny, nx))[1, :, :]
    raise ValueError("Unsupported block layout.")


def integrate_binary_history(phi_path: str, pressure_path: str, nx: int, ny: int, dx: float, dy: float):
    """Reconstructs all saved frames and integrates pressure forces across grad(phi)."""
    dtype, offset, block_size = detect_binary_layout(phi_path, nx, ny)
    if dtype is None:
        print("   [WARN] Could not decode binary layout.")
        return None

    item_size = np.dtype(dtype).itemsize
    count = (os.path.getsize(pressure_path) - offset) // item_size
    phi_stream = np.fromfile(phi_path, dtype=dtype, count=count, offset=offset)
    p_stream = np.fromfile(pressure_path, dtype=dtype, count=count, offset=offset)

    frame_offsets = []
    idx = len(phi_stream) - block_size
    valid_mask = (phi_stream >= -0.1) & (phi_stream <= 1.1)

    while idx >= 0:
        if valid_mask[idx] and valid_mask[idx + block_size - 1]:
            if np.all(valid_mask[idx : idx + block_size]):
                block = phi_stream[idx : idx + block_size]
                if np.max(block) > 0.5 and np.min(block) < 0.5:
                    frame_offsets.append(idx)
                    idx -= block_size
                    continue
        idx -= 1

    frame_offsets.reverse()
    total_frames = len(frame_offsets)
    if total_frames == 0:
        return None

    best_ld = -float("inf")
    best_lift, best_drag, best_frame = 0.0, 0.0, 0
    cell_area = dx * dy

    for frame_num, start in enumerate(frame_offsets, 1):
        phi_2d = reshape_interior_2d(phi_stream[start : start + block_size], block_size, nx, ny)
        p_2d = reshape_interior_2d(p_stream[start : start + block_size], block_size, nx, ny)

        dphi_dy, dphi_dx = np.gradient(phi_2d, dy, dx)
        lift = float(np.sum(p_2d * dphi_dy) * cell_area)
        drag = float(np.sum(p_2d * dphi_dx) * cell_area)
        ld = lift / drag if drag != 0.0 else 0.0

        if ld > best_ld:
            best_ld = ld
            best_lift = lift
            best_drag = drag
            best_frame = frame_num

    return best_lift, best_drag, best_ld, best_frame, total_frames


def recover_legacy_runs(root_dir: str = ".") -> None:
    print("[INTEGRATOR] Scanning legacy binary outputs without inline CSV logs...\n")
    recovered = []

    for root, _, files in sorted(os.walk(root_dir)):
        if "aerodynamics_log.csv" in files:
            continue

        phi_path = next((os.path.join(root, f) for f in files if f.endswith(".phi_Fluid.p3s")), None)
        p_path = next((os.path.join(root, f) for f in files if f.endswith(".fluiddynamics_pressure.p3s")), None)
        infile_path = next(
            (os.path.join(root, f) for f in files if f.endswith(".infile_saved") or f.endswith(".infile")), None
        )

        if phi_path and p_path and infile_path:
            case_id = os.path.basename(root)
            nx, ny, dx, dy = parse_grid_from_infile(infile_path)
            if nx is None:
                continue

            result = integrate_binary_history(phi_path, p_path, nx, ny, dx, dy)
            if result is not None:
                lift, drag, ld, best_frame, total_frames = result
                recovered.append(
                    {
                        "Case_ID": case_id,
                        "Grid": f"{nx}x{ny}",
                        "Optimal_Frame": f"{best_frame}/{total_frames}",
                        "Peak_L/D": round(ld, 4),
                        "Lift_Lattice": round(lift, 6),
                        "Drag_Lattice": round(drag, 6),
                    }
                )
                print(f"  [OK] {case_id}: Peak L/D = {ld:.4f} at Frame {best_frame}/{total_frames}")

    if recovered:
        pd.DataFrame(recovered).to_csv("legacy_recovered_forces.csv", index=False)
        print("\n[DONE] Saved recovered forces to 'legacy_recovered_forces.csv'.")


if __name__ == "__main__":
    recover_legacy_runs(".")
