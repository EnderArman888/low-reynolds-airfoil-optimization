"""
HPC Post-Processing Pipeline Orchestrator
=========================================
Coordinates automated geometry extraction and effective Angle of Attack (True AoA)
evaluation across large batches of CFD simulations on a Linux HPC cluster.
Reads 'simulation_summary.csv', invokes the solver's isoline extraction CLI on
the optimal timestep frame (with backward frame fallback), runs contour
normalization, computes the effective AoA, and updates the master CSV.
"""

import os
import shutil
import subprocess
import pandas as pd

MASTER_CSV = "simulation_summary.csv"
CONTOUR_SCRIPT = "contour_extractor.py"
AOA_SCRIPT = "compute_true_aoa.py"
ISOLINE_CLI = "isolines"  # Solver CLI utility for level-set extraction


def orchestrate_pipeline() -> None:
    print("[ORCHESTRATOR] Starting automated HPC geometry & AoA pipeline...")

    if not os.path.exists(MASTER_CSV) or os.path.getsize(MASTER_CSV) == 0:
        print(f"[ERROR] '{MASTER_CSV}' is missing or empty. Run data_harvester.py first.")
        return

    try:
        df = pd.read_csv(MASTER_CSV, sep=";")
    except Exception:
        df = pd.read_csv(MASTER_CSV, sep=",")

    for idx, row in df.iterrows():
        case_dir = str(row["Case_ID"]).strip()
        target_frame = row["Frame_Start"]
        is_valid = str(row["Is_Valid"]).strip().upper()
        current_aoa = str(row["True_AoA"]).strip()

        if pd.isna(case_dir) or case_dir == "nan" or not os.path.exists(case_dir):
            continue
        if "NO" in is_valid:
            continue

        # Skip if True AoA is already populated
        if current_aoa not in ["-", "nan", ""] and not pd.isna(current_aoa):
            continue

        try:
            target_frame = int(float(target_frame))
        except (ValueError, TypeError):
            continue

        print(f"\n[CASE] Processing '{case_dir}' (Target Frame: {target_frame})...")

        # Recover locally saved True AoA if already computed
        aoa_txt = os.path.join(case_dir, "true_aoa.txt")
        if os.path.exists(aoa_txt):
            with open(aoa_txt, "r") as f_aoa:
                df.at[idx, "True_AoA"] = f_aoa.read().strip()
            print(f"  [RECOVERED] Loaded existing True AoA = {df.at[idx, 'True_AoA']} deg")
            continue

        # Locate binary phase-field output (.p3s)
        phi_file = next(
            (f for f in os.listdir(case_dir) if f.endswith(".phi_Fluid.p3s") or f.endswith(".phi_Solid.p3s")),
            None,
        )
        if not phi_file:
            print(f"  [WARN] No binary phase-field file (.p3s) found in '{case_dir}'. Skipping.")
            continue

        phi_abs_path = os.path.abspath(os.path.join(case_dir, phi_file))
        case_success = False

        # Backward frame search in case the exact target frame was not flushed to disk
        for offset in range(10):
            frame_idx = target_frame - offset
            if frame_idx < 0:
                break

            out_dat = f"isoline_frame_{frame_idx}.dat"
            cmd = (
                f'{ISOLINE_CLI} "{phi_abs_path}" -p xy -t 0.5 -F {frame_idx} '
                f'-P "terminal=csv;filename={out_dat}"'
            )

            files_before = set(os.listdir(case_dir))
            proc = subprocess.run(
                cmd,
                shell=True,
                cwd=case_dir,
                capture_output=True,
                text=True,
                executable="/bin/bash",
                env=os.environ,
            )
            files_after = set(os.listdir(case_dir))
            new_files = list(files_after - files_before)

            if proc.returncode != 0 or not new_files:
                continue

            # Identify generated numeric isoline file (> 100 bytes)
            valid_dat = None
            for candidate in new_files:
                cand_path = os.path.join(case_dir, candidate)
                if candidate.endswith(".dat") and os.path.getsize(cand_path) > 100:
                    valid_dat = candidate
                    break

            if not valid_dat:
                continue

            print(f"  [SOLVER] Extracted phi=0.5 contour at Frame {frame_idx} -> '{valid_dat}'")

            # Deploy post-processing workers into case directory
            shutil.copy(CONTOUR_SCRIPT, os.path.join(case_dir, CONTOUR_SCRIPT))
            shutil.copy(AOA_SCRIPT, os.path.join(case_dir, AOA_SCRIPT))

            res_contour = subprocess.run(["python3", CONTOUR_SCRIPT, valid_dat], cwd=case_dir)
            norm_dat_path = os.path.join(case_dir, "airfoil_normalized.dat")
            if res_contour.returncode != 0 or not os.path.exists(norm_dat_path):
                continue

            subprocess.run(["python3", AOA_SCRIPT, "airfoil_normalized.dat"], cwd=case_dir)

            if os.path.exists(aoa_txt):
                with open(aoa_txt, "r") as f_aoa:
                    computed_aoa = f_aoa.read().strip()
                df.at[idx, "True_AoA"] = computed_aoa
                print(f"  [SUCCESS] Computed True AoA = {computed_aoa} deg")
                case_success = True
                break

        if not case_success:
            print(f"  [FAIL] Could not extract valid contour for '{case_dir}'.")

    df.to_csv(MASTER_CSV, index=False, sep=";")
    print(f"\n[DONE] Master dataset '{MASTER_CSV}' updated.")


if __name__ == "__main__":
    orchestrate_pipeline()
