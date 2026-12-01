"""
Utility to safely initialize and reset the Master Pan-Cancer Batch Matrix and Checkpoint.
"""

import csv
import json
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOGS_DIR = ROOT / "06_Results_and_Telemetry_Logs" / "master_batch_runs"
CHECKPOINT_FILE = LOGS_DIR / "overnight_8track_checkpoint.json"
CSV_FILE = LOGS_DIR / "pan_cancer_8track_master_matrix.csv"
LOG_FILE = LOGS_DIR / "live_run_output.log"

CSV_FIELDNAMES = [
    "run_timestamp",
    "seed",
    "patient_index",
    "total_patients",
    "primary_cancer",
    "subtype_folder",
    "clinical_status",
    "known_therapy",
    "clinical_outcome",
    "patient_id",
    "track_id",
    "engine_name",
    "option_mode",
    "status",
    "elapsed_seconds",
    "steps_taken",
    "active_drugs",
    "drug_count",
    "inhibited_genes",
    "clinical_drug_regimen",
    "regimen_tier",
    "resistance_immunity_pct",
    "cancer_kill_clean",
    "cancer_kill_noisy",
    "normal_toxicity",
    "clinical_verdict",
    "rejection_reason"
]


def reset_batch():
    LOGS_DIR.mkdir(parents=True, exist_ok=True)

    # Create fresh master CSV with unified 27 columns (including per-patient seed)
    with open(CSV_FILE, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=CSV_FIELDNAMES)
        writer.writeheader()
    print(f"[+] Fresh master matrix initialized: {CSV_FILE} (27 columns)")

    # Reset all track checkpoints cleanly
    checkpoint_data = {
        "completed_patients": [],
        "total_records": 0,
        "last_updated": datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    }
    for cp_name in [
        "overnight_8track_checkpoint.json",
        "overnight_123a_checkpoint.json",
        "overnight_4a_checkpoint.json",
        "overnight_4b_checkpoint.json",
        "overnight_snn_checkpoint.json",
    ]:
        cp_path = LOGS_DIR / cp_name
        with open(cp_path, "w", encoding="utf-8") as f:
            json.dump(checkpoint_data, f, indent=2)
        print(f"[+] Fresh checkpoint initialized: {cp_path}")

    # Re-initialize live log headers
    for log_name in ["live_run_output.log", "live_run_output_123a.log", "live_run_output_4a.log", "live_run_output_4b.log", "live_run_output_snn.log"]:
        lp = LOGS_DIR / log_name
        with open(lp, "w", encoding="utf-8") as f:
            f.write("=" * 100 + "\n")
            f.write(f"TIMO-v2.5 Master Pan-Cancer Batch Run Log ({log_name} | Initialized: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')})\n")
            f.write("=" * 100 + "\n\n")
    print(f"[+] Fresh live logs initialized in: {LOGS_DIR}\n")


if __name__ == "__main__":
    reset_batch()
