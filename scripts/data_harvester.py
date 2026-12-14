"""
Automated Simulation Data Harvester & Aerodynamic Stability Auditor
===================================================================
Walks through parametric CFD simulation directories, parses solver configuration
files (.infile / .infile_saved), audits aerodynamic time-series logs
(aerodynamics_log.csv) to filter initial transients and numerical divergence,
identifies peak and Von Karman time-averaged L/D regimes, and exports a
consolidated summary dataset while preserving manual annotations.
"""

import os
import re
from datetime import datetime
import pandas as pd

# --- PHYSICAL & NUMERICAL AUDIT THRESHOLDS ---
MAX_PHYSICAL_LD = 4.0          # Upper bound for physical L/D at Re = 1000
DIVERGENCE_JUMP_LIMIT = 0.3    # Step-to-step jump threshold indicating numerical blow-up
OSCILLATION_THRESHOLD = 0.05   # Threshold separating steady vs. periodic vortex-shedding regimes
TRANSIENT_CUTOFF_RATIO = 0.25  # Discard initial 25% of simulation timesteps

OUTPUT_CSV = "simulation_summary.csv"


def load_existing_summary(csv_path: str) -> dict:
    """Loads an existing summary CSV to preserve manual validations and True AoA entries."""
    history = {}
    if os.path.exists(csv_path):
        try:
            try:
                df_hist = pd.read_csv(csv_path, sep=";")
            except Exception:
                df_hist = pd.read_csv(csv_path, sep=",")

            df_hist = df_hist.fillna("-")
            for _, row in df_hist.iterrows():
                case_name = str(row.get("Case_ID", "")).strip()
                if case_name and case_name != "-":
                    history[case_name] = row.to_dict()
            print(f"[INFO] Loaded historical summary with {len(history)} existing entries.\n")
        except Exception as exc:
            print(f"[WARN] Could not load previous summary ({exc}). Starting fresh.\n")
    return history


def safe_ld_ratio(lift, drag) -> float:
    """Safely computes the Lift-to-Drag ratio (L/D) avoiding zero-division."""
    try:
        l_val, d_val = float(lift), float(drag)
        if d_val == 0.0:
            return 0.0
        return l_val / d_val
    except (ValueError, TypeError):
        return 0.0


def parse_infile_parameters(infile_path: str, record: dict) -> float:
    """Extracts domain dimensions, flow parameters, and objective weights from solver config."""
    timesteps_per_frame = 2000.0
    try:
        with open(infile_path, "r", errors="ignore") as f:
            content = f.read()

        # Domain dimensions & aspect ratio
        m_len = re.search(r"DefineConst\s*=\s*length\s*,\s*([-+]?\d*\.?\d+)", content, re.IGNORECASE)
        m_hei = re.search(r"DefineConst\s*=\s*height\s*,\s*([-+]?\d*\.?\d+)", content, re.IGNORECASE)
        if m_len:
            record["Domain_X"] = m_len.group(1)
        if m_hei:
            record["Domain_Y"] = m_hei.group(1)
        if m_len and m_hei:
            try:
                record["Aspect_Ratio"] = round(float(m_len.group(1)) / float(m_hei.group(1)), 2)
            except ValueError:
                pass

        # Flow & incidence parameters
        m_re = re.search(r"DefineConst\s*=\s*Reynolds\s*,\s*([-+]?\d*\.?\d+)", content, re.IGNORECASE)
        if m_re:
            record["Reynolds"] = m_re.group(1)

        m_aoa_const = re.search(r"DefineConst\s*=\s*alpha_deg\s*,\s*([-+]?\d*\.?\d+)", content, re.IGNORECASE)
        m_aoa_var = re.search(r"alpha_deg\s*=\s*([-+]?\d*\.?\d+)", content, re.IGNORECASE)
        if m_aoa_const:
            record["Wind_AoA"] = m_aoa_const.group(1)
        elif m_aoa_var:
            record["Wind_AoA"] = m_aoa_var.group(1)

        # Mesh refinement & objective function weights
        m_ref = re.search(r"DefineConst\s*=\s*refinement\s*,\s*(\d+)", content, re.IGNORECASE)
        m_t1 = re.search(r"coeff_term1\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", content, re.IGNORECASE)
        m_t2 = re.search(r"coeff_term2\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", content, re.IGNORECASE)
        m_t4 = re.search(r"coeff_term4\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", content, re.IGNORECASE)
        m_lift = re.search(r"coeff_lift\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", content, re.IGNORECASE)

        if m_t1:
            record["Weight_J1"] = m_t1.group(1)
        if m_t2:
            record["Weight_J2"] = m_t2.group(1)
        if m_t4:
            record["Weight_J4"] = m_t4.group(1)
        if m_lift:
            record["Weight_Lift"] = m_lift.group(1)

        refinement = float(m_ref.group(1)) if m_ref else 1.0
        record["Refinement"] = str(int(refinement))

        # Temporal discretization mapping (Timestep -> Output Frame)
        m_tf = re.search(r"Settings\.writeTimesteps\.TotalFrames\s*=\s*(\d+)", content, re.IGNORECASE)
        m_et = re.search(r"DefineConst\s*=\s*endTime\s*,\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", content, re.IGNORECASE)
        m_dt = re.search(r"DefineConst\s*=\s*delta_t\s*,\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", content, re.IGNORECASE)

        total_frames = float(m_tf.group(1)) if m_tf else 100.0
        end_time = float(m_et.group(1)) if m_et else 2000.0
        delta_t = float(m_dt.group(1)) if m_dt else 0.01

        if total_frames > 0 and delta_t > 0:
            timesteps_per_frame = (end_time / total_frames) / delta_t

    except Exception:
        pass

    return timesteps_per_frame


def evaluate_aerodynamics_log(csv_path: str, record: dict, ts_per_frame: float) -> None:
    """Audits aerodynamics_log.csv for convergence, oscillations, and peak L/D."""
    if not os.path.exists(csv_path):
        return

    try:
        df = pd.read_csv(csv_path, sep=None, engine="python", skipinitialspace=True)
        df.columns = df.columns.str.replace('"', "").str.strip()

        for col in df.columns:
            if df[col].dtype == "object":
                df[col] = df[col].astype(str).str.replace('"', "").str.replace(",", ".")
                df[col] = pd.to_numeric(df[col], errors="coerce")

        if "Timestep" not in df.columns:
            return

        lift_cols = [c for c in df.columns if "lift" in c.lower()]
        drag_cols = [c for c in df.columns if "drag" in c.lower()]
        if not lift_cols or not drag_cols:
            return

        col_lift, col_drag = lift_cols[0], drag_cols[0]

        # Keep only the latest run segment if the log contains solver restarts
        restarts = df[df["Timestep"] == 0].index
        if len(restarts) > 0:
            df = df.iloc[restarts[-1]:].reset_index(drop=True)

        if len(df) < 10:
            return

        ts_max_csv = df["Timestep"].max()
        df["L_D_Ratio"] = df.apply(lambda r: safe_ld_ratio(r[col_lift], r[col_drag]), axis=1)

        # Discard initial setup transient
        df_mature = df[df["Timestep"] > (ts_max_csv * TRANSIENT_CUTOFF_RATIO)].copy()
        if df_mature.empty:
            return

        idx_max = df_mature["L_D_Ratio"].idxmax()
        max_ld = df_mature.loc[idx_max, "L_D_Ratio"]
        ts_max = df_mature.loc[idx_max, "Timestep"]
        sim_pct = (ts_max / ts_max_csv) * 100.0 if ts_max_csv > 0 else 0.0

        record["Sim_Progress"] = f"{round(sim_pct, 2)}%"
        record["Peak_L/D"] = round(max_ld, 4)
        record["Peak_Timestep"] = int(ts_max)
        record["Frame_Start"] = int(ts_max // ts_per_frame) + 2
        record["Frame_End"] = record["Frame_Start"] + 1

        # Step-to-step stability & vortex-shedding classification
        df_mature["Step_Diff"] = df_mature["L_D_Ratio"].diff().abs()
        max_jump = df_mature["Step_Diff"].max()
        mean_ld = df_mature["L_D_Ratio"].mean()

        is_valid = True
        status_note = ""

        if abs(max_ld) > MAX_PHYSICAL_LD:
            is_valid = False
            status_note = f"Non-physical L/D (> {MAX_PHYSICAL_LD})"
        elif max_jump > DIVERGENCE_JUMP_LIMIT:
            is_valid = False
            status_note = f"Numerical divergence (Jump > {DIVERGENCE_JUMP_LIMIT})"
        else:
            if max_jump > OSCILLATION_THRESHOLD:
                status_note = "Oscillatory (Von Karman Shedding)"
                record["Mean_L/D"] = round(mean_ld, 4)
            else:
                status_note = "Steady"

        record["Is_Valid"] = "YES" if is_valid else "NO"
        record["Regime_Note"] = status_note

    except Exception:
        pass


def run_harvester(root_dir: str = ".") -> None:
    print("Scanning simulation directories and auditing aerodynamic logs...\n")
    history = load_existing_summary(OUTPUT_CSV)
    records = []

    for root, _, files in sorted(os.walk(root_dir)):
        infile_path = next((os.path.join(root, f) for f in files if f.endswith(".infile_saved")), None)
        if not infile_path:
            infile_path = next((os.path.join(root, f) for f in files if f.endswith(".infile")), None)
        if not infile_path:
            continue

        case_id = os.path.basename(root)
        mod_date = datetime.fromtimestamp(os.path.getmtime(root)).strftime("%Y-%m-%d %H:%M")

        record = {
            "Last_Modified": mod_date,
            "Case_ID": case_id,
            "Domain_X": "-",
            "Domain_Y": "-",
            "Aspect_Ratio": "-",
            "Reynolds": "-",
            "Wind_AoA": "-",
            "True_AoA": "-",
            "Refinement": "-",
            "Weight_J1": "-",
            "Weight_J2": "-",
            "Weight_J4": "-",
            "Weight_Lift": "-",
            "Peak_L/D": "-",
            "Mean_L/D": "-",
            "Peak_Timestep": "-",
            "Sim_Progress": "-",
            "Frame_Start": "-",
            "Frame_End": "-",
            "Is_Valid": "-",
            "Regime_Note": "-",
        }

        ts_per_frame = parse_infile_parameters(infile_path, record)
        evaluate_aerodynamics_log(os.path.join(root, "aerodynamics_log.csv"), record, ts_per_frame)

        # Recover locally computed True AoA if present
        aoa_file = os.path.join(root, "true_aoa.txt")
        if os.path.exists(aoa_file):
            try:
                with open(aoa_file, "r") as f_aoa:
                    record["True_AoA"] = f_aoa.read().strip()
            except Exception:
                pass

        # Preserve historical manual overrides and True AoA values
        if case_id in history:
            prev_row = history[case_id]
            prev_aoa = str(prev_row.get("True_AoA", "-")).strip()
            if prev_aoa not in ["-", "nan", ""]:
                record["True_AoA"] = prev_aoa

            prev_valid = str(prev_row.get("Is_Valid", "-")).strip().upper()
            if "NO" in prev_valid:
                record["Is_Valid"] = "NO"
                record["Regime_Note"] = prev_row.get("Regime_Note", "Manually Excluded")

        records.append(record)

    if records:
        df_out = pd.DataFrame(records)
        df_out["Sort_LD"] = pd.to_numeric(df_out["Peak_L/D"], errors="coerce")
        df_out = df_out.sort_values(by=["Is_Valid", "Sort_LD"], ascending=[False, False]).drop(columns=["Sort_LD"])
        df_out.to_csv(OUTPUT_CSV, index=False, sep=";")
        print(f"[DONE] Exported '{OUTPUT_CSV}' with {len(df_out)} processed cases.")
    else:
        print("[WARN] No valid simulation configuration files found.")


if __name__ == "__main__":
    run_harvester(".")
