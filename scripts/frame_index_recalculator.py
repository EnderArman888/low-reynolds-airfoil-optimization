"""
Output Frame Index Recalculator (Early-Terminated Simulations)
==============================================================
When an HPC simulation terminates prior to its scheduled endTime (e.g., wall-time
limit reached), the nominal timestep-to-frame mapping shifts relative to the
written output frames. This utility recalculates the physical frame index using
the relative simulation progress percentage and re-queues pending cases for
contour extraction.
"""

import pandas as pd

MASTER_CSV = "simulation_summary.csv"
TOTAL_PHYSICAL_FRAMES = 20  # Total frames written by solver at 100% completion


def recalculate_frame_indices(csv_path: str = MASTER_CSV, total_frames: int = TOTAL_PHYSICAL_FRAMES) -> None:
    print("[RECALCULATOR] Adjusting frame indices for early-terminated runs...")

    try:
        df = pd.read_csv(csv_path, sep=";")
    except Exception:
        df = pd.read_csv(csv_path, sep=",")

    repaired_count = 0

    for idx, row in df.iterrows():
        aoa = str(row.get("True_AoA", "-")).strip()
        if aoa in ["-", "nan", ""]:
            pct_str = str(row.get("Sim_Progress", "0")).replace("%", "").replace(",", ".")
            try:
                progress_ratio = float(pct_str) / 100.0
                adjusted_frame = int(round(progress_ratio * total_frames))
                df.at[idx, "Frame_Start"] = adjusted_frame
                df.at[idx, "Is_Valid"] = "YES"
                repaired_count += 1
                print(f"  -> {row['Case_ID']}: Progress {row['Sim_Progress']} -> Frame {adjusted_frame}")
            except ValueError as exc:
                print(f"  [WARN] Could not parse progress for {row['Case_ID']}: {exc}")

    df.to_csv(csv_path, sep=";", index=False)
    print(f"\n[DONE] Updated {repaired_count} cases in '{csv_path}'.")


if __name__ == "__main__":
    recalculate_frame_indices()
