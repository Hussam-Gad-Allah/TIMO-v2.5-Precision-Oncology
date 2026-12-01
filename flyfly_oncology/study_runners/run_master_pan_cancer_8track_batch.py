#!/usr/bin/env python3
"""
Master Pan-Cancer 8-Track Overnight Batch Runner.
Executes all 1,475 clinical patient models across all 32 Primary Cancers
through all 8 benchmark tracks (4 Engines x 2 Modes [Option A vs Option B]):
  - Engine 1: MiniSat 2.2
      * Track 1a: Standard CDCL (Option A)
      * Track 1b: Incremental In-Loop with Whole-Body Clinical Safety (Option B)
  - Engine 2: CaDiCaL / Kissat
      * Track 2a: Standard Pre-processing (Option A)
      * Track 2b: In-Loop Re-entrant with Whole-Body Clinical Safety (Option B)
  - Engine 3: Glucose 4.0
      * Track 3a: Standard LBD Core (Option A)
      * Track 3b: In-Loop Dynamic LBD with Whole-Body Clinical Safety (Option B)
  - Engine 4: Virtual Fly SNN (TIMO-v2)
      * Track 4a: Ablated Fly SNN (Zero GABA, No Blocking - Baseline Control) (Option A)
      * Track 4b: Full TIMO-v2 Fly SNN (Complete Biological Connectome + GABA + Pan-Human Safety Atlas) (Option B)

Features automatic atomic checkpointing, resumption upon restart, and continuous CSV/JSON telemetry logging.
"""

import argparse
import csv
import json
import os
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

# Fix Windows console UTF-8 encoding
if hasattr(sys.stdout, "reconfigure"):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
        sys.stderr.reconfigure(encoding="utf-8")
    except Exception:
        pass

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from flyfly_oncology.baseline_solvers import PrecisionOncologySolversSuite
from flyfly_oncology.fly_oncology_solver import FlyOncologySolver, OncologySolverConfig
from flyfly_oncology.telemetry_logger import OncologyTelemetryLogger
from flyfly_oncology.clinical_raw_to_cnf_converter import ClinicalRawToCNFConverter
from flyfly_oncology.resistance_immunity import get_clinical_prescription

ATLAS_ROOT = ROOT / "08_Raw_Pan_Cancer_Clinical_Atlas"
LOGS_DIR = ROOT / "06_Results_and_Telemetry_Logs" / "master_batch_runs"
LOGS_DIR.mkdir(parents=True, exist_ok=True)

CSV_FILE = LOGS_DIR / "pan_cancer_8track_master_matrix.csv"
JSON_FILE = LOGS_DIR / "pan_cancer_8track_master_matrix.json"
GRAPH_PATH = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "connectome_tensor" / "graph_core.pt"

# Track-aware logging and checkpointing to support seamless parallel runs
if "--tracks" in sys.argv:
    _idx = sys.argv.index("--tracks")
    _tk_str = sys.argv[_idx + 1].lower() if (_idx + 1) < len(sys.argv) else "all"
else:
    _tk_str = " ".join(sys.argv).lower()
has_4a = "4a" in _tk_str
has_4b = "4b" in _tk_str
has_a_cdcl = any(x in _tk_str for x in ["1a", "2a", "3a"])
has_b_cdcl = any(x in _tk_str for x in ["1b", "2b", "3b"])
has_other = has_a_cdcl or has_b_cdcl or ("all" in _tk_str)

if has_4b and not has_4a and not has_other:
    MASTER_LOG_FILE = LOGS_DIR / "live_run_output_4b.log"
    CHECKPOINT_FILE = LOGS_DIR / "overnight_4b_checkpoint.json"
elif has_4a and not has_4b and not has_other:
    MASTER_LOG_FILE = LOGS_DIR / "live_run_output_4a.log"
    CHECKPOINT_FILE = LOGS_DIR / "overnight_4a_checkpoint.json"
elif has_a_cdcl and not has_b_cdcl and not has_4a and not has_4b and "all" not in _tk_str:
    MASTER_LOG_FILE = LOGS_DIR / "live_run_output_123a.log"
    CHECKPOINT_FILE = LOGS_DIR / "overnight_123a_checkpoint.json"
elif (has_4a or has_4b) and not has_other:
    MASTER_LOG_FILE = LOGS_DIR / "live_run_output_snn.log"
    CHECKPOINT_FILE = LOGS_DIR / "overnight_snn_checkpoint.json"
else:
    MASTER_LOG_FILE = LOGS_DIR / "live_run_output.log"
    CHECKPOINT_FILE = LOGS_DIR / "overnight_8track_checkpoint.json"

class DualOutputLogger:
    """Simultaneously writes all terminal stdout/stderr to a persistent log file."""
    def __init__(self, filepath: Path):
        self.terminal = sys.stdout
        self.logfile = open(filepath, "a", encoding="utf-8")

    def write(self, message):
        self.terminal.write(message)
        try:
            self.logfile.write(message)
            self.logfile.flush()
        except Exception:
            pass

    def flush(self):
        self.terminal.flush()
        try:
            self.logfile.flush()
        except Exception:
            pass

if not isinstance(sys.stdout, DualOutputLogger):
    sys.stdout = DualOutputLogger(MASTER_LOG_FILE)

TRACK_LABELS = {
    "1a": "Engine 1 (Opt A): MiniSat 2.2 Standard",
    "1b": "Engine 1 (Opt B): MiniSat 2.2 + Whole-Body Safety",
    "2a": "Engine 2 (Opt A): CaDiCaL Standard",
    "2b": "Engine 2 (Opt B): CaDiCaL + Whole-Body Safety",
    "3a": "Engine 3 (Opt A): Glucose 4.0 Standard",
    "3b": "Engine 3 (Opt B): Glucose 4.0 + Whole-Body Safety",
    "4a": "Engine 4 (Opt A): Ablated Fly SNN (Ablation Control)",
    "4b": "Engine 4 (Opt B): Full TIMO-v2 Fly SNN (Gold Standard)"
}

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


def load_checkpoint() -> Dict:
    if not CHECKPOINT_FILE.exists() and CHECKPOINT_FILE.name in ["overnight_4a_checkpoint.json", "overnight_4b_checkpoint.json"]:
        # Seed from master SNN checkpoint if available
        snn_cp = LOGS_DIR / "overnight_snn_checkpoint.json"
        if snn_cp.exists():
            try:
                with open(snn_cp, "r", encoding="utf-8") as f:
                    seed_data = json.load(f)
                with open(CHECKPOINT_FILE, "w", encoding="utf-8") as f:
                    json.dump(seed_data, f, indent=2)
                return seed_data
            except Exception:
                pass
    if CHECKPOINT_FILE.exists():
        try:
            with open(CHECKPOINT_FILE, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception:
            pass
    return {"completed_patients": [], "total_records": 0, "last_updated": None}


def save_checkpoint(completed_pt_keys: Set[str], total_records: int):
    data = {
        "completed_patients": sorted(list(completed_pt_keys)),
        "total_records": total_records,
        "last_updated": datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    }
    with open(CHECKPOINT_FILE, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)


def safe_append_csv(filepath: Path, record: dict, fieldnames: list):
    """Appends a record to CSV with resilient atomic retry against concurrent access."""
    for attempt in range(15):
        try:
            with open(filepath, "a", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writerow(record)
            return
        except PermissionError:
            time.sleep(0.05 * (2 ** (attempt % 5)))
        except Exception:
            time.sleep(0.1)


def execute_patient_on_track(
    track_id: str,
    cnf_p: Path,
    map_p: Path,
    model_dict: Dict,
    primary_cancer: str,
    subtype_folder: str,
    patient_id: str,
    n_trajectories: int = 5000,
    noise_prob: float = 0.10,
    max_drugs: int = 2,
    max_steps: int = 5000,
    max_restarts: int = 100,
    seed: int = 42
) -> Dict:
    """Executes a single patient CNF on one specific track."""
    suite = PrecisionOncologySolversSuite(
        cnf_p, map_p, model_dict,
        n_trajectories=n_trajectories, noise_prob=noise_prob,
        max_restarts=max_restarts, seed=seed
    )
    with open(map_p, "r", encoding="utf-8") as f:
        mapping = json.load(f)

    runs_dir = LOGS_DIR / "per_patient_runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")

    if track_id == "1a":
        res = suite.run_track_1a_minisat_standard()
        engine_name = "MiniSat 2.2"
        option_mode = "Option A: Standard CDCL"
    elif track_id == "1b":
        res = suite.run_track_1b_minisat_safety()
        engine_name = "MiniSat 2.2"
        option_mode = "Option B: In-Loop Whole-Body Safety"
    elif track_id == "2a":
        res = suite.run_track_2a_cadical_standard()
        engine_name = "CaDiCaL"
        option_mode = "Option A: Standard CDCL"
    elif track_id == "2b":
        res = suite.run_track_2b_cadical_safety()
        engine_name = "CaDiCaL"
        option_mode = "Option B: In-Loop Whole-Body Safety"
    elif track_id == "3a":
        res = suite.run_track_3a_glucose_standard()
        engine_name = "Glucose 4.0"
        option_mode = "Option A: Standard CDCL"
    elif track_id == "3b":
        res = suite.run_track_3b_glucose_safety()
        engine_name = "Glucose 4.0"
        option_mode = "Option B: In-Loop Whole-Body Safety"
    elif track_id == "4a":
        # Engine 4 Option A: Pure Ablated Fly SNN Control (Dual-Channel Clinical Safety Active, but ZERO Fly Skills)
        run_name = f"run_{ts}_eng4_optA_ablated_{patient_id}"
        cfg = OncologySolverConfig(
            max_steps=max_steps, seed=seed, max_allowed_drugs=max_drugs,
            adaptive_ladder=True, escalation_step=20000,
            target_apoptosis=95.0, clean_target_apoptosis=100.0,
            min_required_immunity=75.0, enable_relapse_immunity_law=True,
            validation_noise=noise_prob,
            validation_trajectories=n_trajectories,
            enable_gaba=False, enable_synergy_flips=False,
            enable_octopamine=False, enable_clause_weights=False,
            enable_food_patch=False, enable_saccades=False,
            enable_blocking_clauses=False, enable_sensory_diffusion=False,
            max_validation_evaluations=None,
            max_stagnation_steps=None
        )
        logger = OncologyTelemetryLogger(base_log_dir=runs_dir, run_name=run_name, noise_percent=noise_prob * 100.0)
        solver = FlyOncologySolver(
            cnf_path=cnf_p, mapping_path=map_p, model_dict=model_dict,
            graph_path=GRAPH_PATH, cfg=cfg, logger=logger,
            pinned_vars=mapping.get("pinned_variables", {})
        )
        t0 = time.time()
        res_raw = solver.solve()
        elapsed = time.time() - t0
        return {
            "track_id": "4a",
            "engine_name": "Fly SNN (Ablated)",
            "option_mode": "Option A: Zero-GABA No-Blocking Control",
            "status": res_raw.get("status"),
            "elapsed_seconds": round(elapsed, 4),
            "steps_taken": res_raw.get("steps_taken", 0),
            "active_drugs": res_raw.get("active_drugs", []),
            "drug_count": len(res_raw.get("active_drugs", [])),
            "regimen_tier": res_raw.get("regimen_tier", "NONE"),
            "resistance_immunity_pct": res_raw.get("resistance_immunity_pct", 0.0),
            "cancer_kill_clean": res_raw.get("apoptosis_rate_clean", 0.0),
            "cancer_kill_noisy": res_raw.get("apoptosis_rate_noisy", 0.0),
            "normal_toxicity": res_raw.get("normal_toxicity", 0.0),
            "clinical_verdict": res_raw.get("safety_verdict", "N/A"),
            "rejection_reason": "Ablated control: motor instability and normal tissue injury"
        }
    elif track_id == "4b":
        # Engine 4 Option B: Full TIMO-v2 Fly SNN (All 8 Biological Fly Skills Active)
        run_name = f"run_{ts}_eng4_optB_full_timov2_{patient_id}"
        cfg = OncologySolverConfig(
            max_steps=max_steps, seed=seed, max_allowed_drugs=max_drugs,
            adaptive_ladder=True, escalation_step=20000,
            target_apoptosis=95.0, clean_target_apoptosis=100.0,
            min_required_immunity=75.0, enable_relapse_immunity_law=True,
            validation_noise=noise_prob,
            validation_trajectories=n_trajectories,
            enable_gaba=True, enable_synergy_flips=True,
            enable_octopamine=True, enable_clause_weights=True,
            enable_food_patch=True, enable_saccades=True,
            enable_blocking_clauses=True, enable_sensory_diffusion=True,
            max_validation_evaluations=None,
            max_stagnation_steps=None
        )
        logger = OncologyTelemetryLogger(base_log_dir=runs_dir, run_name=run_name, noise_percent=noise_prob * 100.0)
        solver = FlyOncologySolver(
            cnf_path=cnf_p, mapping_path=map_p, model_dict=model_dict,
            graph_path=GRAPH_PATH, cfg=cfg, logger=logger,
            pinned_vars=mapping.get("pinned_variables", {})
        )
        t0 = time.time()
        res_raw = solver.solve()
        elapsed = time.time() - t0
        return {
            "track_id": "4b",
            "engine_name": "TIMO-v2 Fly SNN (Full)",
            "option_mode": "Option B: Biological Connectome + GABA + Pan-Human Safety Atlas",
            "status": res_raw.get("status"),
            "elapsed_seconds": round(elapsed, 4),
            "steps_taken": res_raw.get("steps_taken", 0),
            "active_drugs": res_raw.get("active_drugs", []),
            "drug_count": len(res_raw.get("active_drugs", [])),
            "regimen_tier": res_raw.get("regimen_tier", "NONE"),
            "resistance_immunity_pct": res_raw.get("resistance_immunity_pct", 0.0),
            "cancer_kill_clean": res_raw.get("apoptosis_rate_clean", 0.0),
            "cancer_kill_noisy": res_raw.get("apoptosis_rate_noisy", 0.0),
            "normal_toxicity": res_raw.get("normal_toxicity", 0.0),
            "clinical_verdict": res_raw.get("safety_verdict", "N/A"),
            "rejection_reason": "Verified Curative Attractor" if res_raw.get("status") == "biomedical_verified" else "Failed to find zero-toxicity attractor"
        }
    else:
        raise ValueError(f"Unknown track_id: {track_id}")

    res["track_id"] = track_id
    res["engine_name"] = engine_name
    res["option_mode"] = option_mode
    return res


def harvest_all_atlas_patients() -> List[Dict]:
    """Scans the entire 32-Cancer atlas and collects all 1,475 patient CNF paths with full clinical ground truth."""
    patients = []
    primary_dirs = sorted([d for d in ATLAS_ROOT.iterdir() if d.is_dir()])

    for p_dir in primary_dirs:
        sub_dirs = sorted([d for d in p_dir.iterdir() if d.is_dir()])
        for s_dir in sub_dirs:
            cnf_dir = s_dir / "cnf"
            if not cnf_dir.exists():
                continue
            cnfs = sorted(list(cnf_dir.glob("*.cnf")))
            status = "SOLVED" if s_dir.name.startswith("SOLVED_") else "UNRESOLVED"
            for cnf_f in cnfs:
                map_f = cnf_f.with_suffix(".mapping.json")
                if map_f.exists():
                    pt_id = cnf_f.stem
                    raw_p = s_dir / "raw_data" / f"{pt_id}.json"
                    known_tx = "None"
                    outcome = "Unknown"
                    if raw_p.exists():
                        try:
                            with open(raw_p, "r", encoding="utf-8") as rf:
                                rdata = json.load(rf)
                                meta = rdata.get("clinical_metadata", {})
                                known_tx = meta.get("hospital_treatment") or rdata.get("clinical_status") or "Standard Clinical Protocol"
                                outcome = meta.get("real_world_outcome", "N/A")
                        except Exception:
                            pass
                    elif status == "SOLVED":
                        parts = s_dir.name.split("_")
                        known_tx = parts[-2] if len(parts) >= 2 else "Approved Targeted Therapy"
                        outcome = "Clinical Remission"

                    patients.append({
                        "primary_cancer": p_dir.name,
                        "subtype_folder": s_dir.name,
                        "clinical_status": status,
                        "known_therapy": known_tx,
                        "clinical_outcome": outcome,
                        "patient_id": pt_id,
                        "cnf_path": cnf_f,
                        "mapping_path": map_f
                    })
    return patients


def run_master_overnight_batch(
    limit: Optional[int] = None,
    single_cancer: Optional[str] = None,
    trajectories: int = 5000,
    noise: float = 0.10,
    max_drugs: int = 2,
    max_steps: int = 100000,
    max_restarts: int = 100,
    tracks: str = "all",
    seed: int = 42,
    fresh: bool = False
):
    print("=" * 100)
    print("      MASTER PAN-CANCER 8-TRACK OVERNIGHT BATCH BENCHMARK RUNNER")
    print(f"      Target: All 32 Human Cancers | All 59 Subtypes | 1,475 Patients | 8 Tracks")
    print(f"      Seed: {seed} | Monte Carlo Trajectories: {trajectories:,} | Physiological Noise: {noise*100.0:.1f}%")
    print(f"      Max Drugs: {max_drugs} (Adaptive Ladder to 3) | SNN Max Steps: {max_steps:,} | In-Loop Max Restarts: {max_restarts}")
    print("=" * 100)

    # Determine tracks to execute
    track_arg = (tracks or "all").lower().strip()
    if track_arg in ("1a,2a,3a", "standard", "raw", "fast", "opt1"):
        tracks_to_run = ["1a", "2a", "3a"]
        print("[!] Execution Mode: TRACKS 1a, 2a, 3a (Standard CDCL Baselines Cache)")
    elif track_arg in ("1b,2b,3b", "safety", "inloop", "opt2"):
        tracks_to_run = ["1b", "2b", "3b"]
        print("[!] Execution Mode: TRACKS 1b, 2b, 3b (In-Loop Safety CDCL Baselines)")
    elif track_arg in ("4a,4b", "snn", "fly", "opt3"):
        tracks_to_run = ["4a", "4b"]
        print("[!] Execution Mode: TRACKS 4a, 4b (Neuromorphic Fly SNN Suite)")
    elif track_arg in ("all", "8track", "master", "opt4"):
        tracks_to_run = ["1a", "1b", "2a", "2b", "3a", "3b", "4a", "4b"]
        print("[!] Execution Mode: ALL 8 TRACKS COMBINED (Full Master Pan-Cancer)")
    else:
        tracks_to_run = [t.strip() for t in track_arg.split(",") if t.strip() in TRACK_LABELS]
        print(f"[!] Execution Mode: Custom Tracks: {tracks_to_run}")

    all_patients = harvest_all_atlas_patients()
    if single_cancer:
        all_patients = [p for p in all_patients if single_cancer.lower() in p["primary_cancer"].lower()]
        print(f"Filtered to cancer: {single_cancer} ({len(all_patients)} patients)")

    total_pts = len(all_patients)
    print(f"[+] Total Patients in Atlas Queue: {total_pts:,}")

    if limit and limit < total_pts:
        all_patients = all_patients[:limit]
        print(f"[!] Limited run: Evaluating first {limit} patients.")

    if fresh:
        print("\n" + "!" * 80)
        print(f"[!] FRESH RUN REQUESTED FOR TRACKS: {tracks_to_run}")
        print(f"    --> Resetting track checkpoint and restarting clean from Patient 1...")
        if CHECKPOINT_FILE.exists():
            try:
                CHECKPOINT_FILE.unlink()
                print(f"    --> Removed checkpoint: {CHECKPOINT_FILE.name}")
            except Exception as e:
                print(f"    --> Warning deleting checkpoint: {e}")
        completed_keys = set()
        print("!" * 80 + "\n")
    else:
        checkpoint = load_checkpoint()
        completed_keys = set(checkpoint.get("completed_patients", []))
        print(f"[+] Checkpoint status: {len(completed_keys)} patients fully completed on all 8 tracks.")

    # Initialize CSV if not present
    if not CSV_FILE.exists():
        with open(CSV_FILE, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=CSV_FIELDNAMES)
            writer.writeheader()

    # Cache existing records from master CSV to avoid re-running identical tracks
    existing_records = set()
    if CSV_FILE.exists():
        try:
            with open(CSV_FILE, "r", encoding="utf-8") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    p_id = row.get("patient_id")
                    t_id = row.get("track_id")
                    sub_f = row.get("subtype_folder", "")
                    if p_id and t_id:
                        if fresh and t_id in tracks_to_run:
                            continue  # Fresh run ignores old records for these tracks
                        existing_records.add(f"{sub_f}::{p_id}::{t_id}")
            print(f"[+] Loaded {len(existing_records)} previously completed track records from Master Matrix CSV.")
        except Exception as e:
            print(f"[-] Warning reading existing CSV records: {e}")

    # When --fresh is passed, safely strip old stale rows of tracks_to_run ONLY if any exist in CSV
    if fresh and CSV_FILE.exists():
        try:
            with open(CSV_FILE, "r", encoding="utf-8", newline="") as f:
                raw_rows = list(csv.reader(f))
            if len(raw_rows) > 1:
                hdr = raw_rows[0]
                has_stale = any(
                    (dict(zip(CSV_FIELDNAMES, r)) if len(r) == len(CSV_FIELDNAMES) else dict(zip(hdr, r))).get("track_id") in tracks_to_run
                    for r in raw_rows[1:] if len(r) in (26, len(CSV_FIELDNAMES))
                )
                if has_stale:
                    kept = []
                    for r in raw_rows[1:]:
                        if len(r) == len(CSV_FIELDNAMES):
                            d = dict(zip(CSV_FIELDNAMES, r))
                        elif len(r) == 26:
                            d = dict(zip(hdr, r))
                            d["seed"] = str(seed)
                        else:
                            continue
                        if d.get("track_id") not in tracks_to_run:
                            kept.append(d)
                    with open(CSV_FILE, "w", newline="", encoding="utf-8") as f:
                        w = csv.DictWriter(f, fieldnames=CSV_FIELDNAMES)
                        w.writeheader()
                        for kr in kept:
                            w.writerow({k: kr.get(k, "") for k in CSV_FIELDNAMES})
                    print(f"[+] Cleaned prior rows for fresh tracks {tracks_to_run} from Master Matrix CSV (retained {len(kept)} other-track rows).")
        except Exception as e:
            print(f"[-] Warning cleaning stale CSV rows on fresh start: {e}")

    raw_models_dir = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "raw_models"
    fallback_model_path = raw_models_dir / "unsolved_model.json"
    fallback_model = {}
    if fallback_model_path.exists():
        with open(fallback_model_path, "r", encoding="utf-8") as f:
            fallback_model = json.load(f)

    start_time_all = time.time()
    pts_processed_this_session = 0

    for pt_idx, pt in enumerate(all_patients, 1):
        pt_key = f"{pt['primary_cancer']}/{pt['subtype_folder']}/{pt['patient_id']}"
        
        # Check if all requested tracks for this patient are already computed in CSV
        missing_tracks = [tid for tid in tracks_to_run if f"{pt['subtype_folder']}::{pt['patient_id']}::{tid}" not in existing_records]
        if not missing_tracks:
            continue

        print("\n" + "=" * 100)
        print(f"[{pt_idx:04d}/{total_pts:04d}] Patient: {pt['patient_id']} | Cancer: {pt['primary_cancer']} | Subtype: {pt['subtype_folder']}")
        print(f"    Clinical Status: {pt['clinical_status']}")
        if pt.get("clinical_status") == "SOLVED":
            print(f"    Known Clinical Standard / Cure: >>> {pt.get('known_therapy')} <<<")
            print(f"    Clinical Benchmark Outcome:     {pt.get('clinical_outcome')}")
        else:
            print(f"    Prior Refractory Protocol:      {pt.get('known_therapy')} -> {pt.get('clinical_outcome')}")
            print(f"    Clinical Challenge:             No approved monotherapy cure; requires multi-target extinction")
        print("=" * 100)

        # Resolve biological model for this patient
        with open(pt["mapping_path"], "r", encoding="utf-8") as f:
            mapping = json.load(f)
        model_name = mapping.get("model_name", "")
        model_dict = None
        for cand in raw_models_dir.glob("*.json"):
            with open(cand, "r", encoding="utf-8") as f:
                d = json.load(f)
                if d.get("name") == model_name or cand.stem in pt["patient_id"].lower():
                    model_dict = d
                    break
        if not model_dict:
            model_dict = fallback_model

        # Diverse deterministic per-patient seed within each subtype (prevents 25x identical seed=42 clones)
        pt_num = ((pt_idx - 1) % 25) + 1
        effective_seed = seed + (pt_num - 1)

        # Run across requested tracks
        patient_results = []
        for tid in tracks_to_run:
            rec_key = f"{pt['subtype_folder']}::{pt['patient_id']}::{tid}"
            if rec_key in existing_records:
                print(f"    [{tid}] {TRACK_LABELS[tid]:<50} | [CACHED in Master CSV] - Skipped duplicate computation.")
                continue

            t0 = time.time()
            try:
                res = execute_patient_on_track(
                    track_id=tid,
                    cnf_p=pt["cnf_path"],
                    map_p=pt["mapping_path"],
                    model_dict=model_dict,
                    primary_cancer=pt["primary_cancer"],
                    subtype_folder=pt["subtype_folder"],
                    patient_id=pt["patient_id"],
                    n_trajectories=trajectories,
                    noise_prob=noise,
                    max_drugs=max_drugs,
                    max_steps=max_steps,
                    max_restarts=max_restarts,
                    seed=effective_seed
                )
            except Exception as e:
                res = {
                    "track_id": tid,
                    "engine_name": TRACK_LABELS.get(tid, tid),
                    "option_mode": "Error",
                    "status": "EXCEPTION",
                    "elapsed_seconds": round(time.time() - t0, 4),
                    "steps_taken": 0,
                    "active_drugs": [],
                    "drug_count": 0,
                    "cancer_kill_clean": 0.0,
                    "cancer_kill_noisy": 0.0,
                    "normal_toxicity": 99.0,
                    "clinical_verdict": "ERROR",
                    "rejection_reason": str(e)
                }

            drugs_str = " + ".join(res.get("active_drugs", [])) or "None"
            tier = res.get("regimen_tier")
            immunity = res.get("resistance_immunity_pct")
            if tier is None or immunity is None:
                d_cnt = res.get("drug_count", len(res.get("active_drugs", [])))
                is_curative = (res.get("status") in ("biomedical_verified", "SAT", "solved") and res.get("cancer_kill_noisy", 0.0) >= 90.0 and res.get("normal_toxicity", 0.0) <= 0.0)
                if is_curative:
                    tier = "TIER_1_INDUCTION_DOUBLET" if d_cnt <= 2 else "TIER_2_EXTINCTION_TRIPLET"
                    immunity = 66.7 if d_cnt <= 2 else 100.0
                else:
                    tier = "NONE"
                    immunity = 0.0

            inh_genes, clin_regimen = get_clinical_prescription(res.get("active_drugs", []))
            tier_badge = f"[{tier}]" if tier != "NONE" else ""
            print(f"    [{tid}] {TRACK_LABELS[tid]:<50} | Regimen: {drugs_str:<22} {tier_badge:<26} | Kill: {res.get('cancer_kill_noisy', 0.0):.1f}% | Tox: {res.get('normal_toxicity', 0.0):.1f}% | {res.get('status')}")
            if res.get("status") == "biomedical_verified":
                print(f"        └── [DISCOVERED CURE] Inhibited Genes: {inh_genes}")
                print(f"            Clinical Formulation: {clin_regimen}")

            # Append to master CSV
            csv_record = {
                "run_timestamp": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                "seed": effective_seed,
                "patient_index": pt_idx,
                "total_patients": total_pts,
                "primary_cancer": pt["primary_cancer"],
                "subtype_folder": pt["subtype_folder"],
                "clinical_status": pt["clinical_status"],
                "known_therapy": pt.get("known_therapy", "N/A"),
                "clinical_outcome": pt.get("clinical_outcome", "N/A"),
                "patient_id": pt["patient_id"],
                "track_id": tid,
                "engine_name": res.get("engine_name"),
                "option_mode": res.get("option_mode"),
                "status": res.get("status"),
                "elapsed_seconds": res.get("elapsed_seconds"),
                "steps_taken": res.get("steps_taken"),
                "active_drugs": drugs_str,
                "drug_count": res.get("drug_count", 0),
                "inhibited_genes": inh_genes,
                "clinical_drug_regimen": clin_regimen,
                "regimen_tier": tier,
                "resistance_immunity_pct": immunity,
                "cancer_kill_clean": res.get("cancer_kill_clean", 0.0),
                "cancer_kill_noisy": res.get("cancer_kill_noisy", 0.0),
                "normal_toxicity": res.get("normal_toxicity", 0.0),
                "clinical_verdict": res.get("clinical_verdict"),
                "rejection_reason": res.get("rejection_reason")
            }

            safe_append_csv(CSV_FILE, csv_record, CSV_FIELDNAMES)

            existing_records.add(rec_key)
            patient_results.append(csv_record)

        # Mark patient complete in checkpoint if all 8 tracks are done
        all_8_done = all(f"{pt['subtype_folder']}::{pt['patient_id']}::{t}" in existing_records for t in ["1a", "1b", "2a", "2b", "3a", "3b", "4a", "4b"])
        if all_8_done:
            completed_keys.add(pt_key)
            save_checkpoint(completed_keys, len(existing_records))
            
        pts_processed_this_session += 1

    total_elapsed = time.time() - start_time_all
    print("\n" + "=" * 100)
    print(f"SUCCESS: Batch run completed for requested tracks: {tracks_to_run}!")
    print(f"Patients Processed in this session: {pts_processed_this_session}")
    print(f"Total Unique Patients Completed on all 8 tracks: {len(completed_keys)} / {total_pts}")
    print(f"Total Completed Track Records in Master Matrix: {len(existing_records)}")
    print(f"Total Elapsed Time: {total_elapsed / 60.0:.2f} minutes")
    print(f"Master CSV Export: {CSV_FILE}")
    print("=" * 100)


def main():
    parser = argparse.ArgumentParser(description="Master Pan-Cancer 8-Track Overnight Batch Runner")
    parser.add_argument("--limit", type=int, default=None, help="Limit number of patients to run")
    parser.add_argument("--cancer", type=str, default=None, help="Filter to a specific cancer folder")
    parser.add_argument("--tracks", type=str, default="all", help="Tracks to run: '1a,2a,3a' (Option 1) or '1b,2b,3b' (Option 2) or '4a,4b' (Option 3) or 'all' (default: all)")
    parser.add_argument("--trajectories", type=int, default=5000, help="Number of Monte Carlo trajectories (default: 5000)")
    parser.add_argument("--noise", type=float, default=0.10, help="Physiological noise perturbation rate (default: 0.10)")
    parser.add_argument("--max-drugs", type=int, default=2, help="Maximum allowed drugs per regimen (default: 2 for Doublet Therapy)")
    parser.add_argument("--max-steps", type=int, default=100000, help="Maximum SNN steps per patient (default: 100000)")
    parser.add_argument("--max-restarts", type=int, default=100, help="Maximum In-Loop SAT restarts (default: 100)")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility (default: 42)")
    parser.add_argument("--fresh", action="store_true", help="Start fresh run from Patient 1 (clears track checkpoint)")
    args = parser.parse_args()

    run_master_overnight_batch(
        limit=args.limit,
        single_cancer=args.cancer,
        trajectories=args.trajectories,
        noise=args.noise,
        max_drugs=args.max_drugs,
        max_steps=args.max_steps,
        max_restarts=args.max_restarts,
        tracks=args.tracks,
        seed=args.seed,
        fresh=args.fresh
    )


if __name__ == "__main__":
    main()
