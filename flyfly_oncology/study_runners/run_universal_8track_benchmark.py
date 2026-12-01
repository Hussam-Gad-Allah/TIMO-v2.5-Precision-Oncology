#!/usr/bin/env python3
"""
Universal 8-Track Benchmark Platform for Precision Oncology.
Enables running and comparing:
- Track 1a: MiniSat 2.2 Standard (Global Baseline)
- Track 1b: MiniSat 2.2 + Clinical Safety Rules
- Track 2a: CaDiCaL / Kissat Standard (SAT Competition Winner)
- Track 2b: CaDiCaL / Kissat + Clinical Safety Rules
- Track 3a: Glucose 4.0 Standard
- Track 3b: Glucose 4.0 + Clinical Safety Rules
- Track 4:  Ablated Fly SNN (Zero GABA, No Blocking Clauses)
- Track 5:  Full TIMO-v2 Drosophila Connectome SNN

Can be executed on any .cnf benchmark (CML, APL, DIPG, PDAC, AML, etc.).
"""

import argparse
import json
import os
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

# Fix UTF-8 encoding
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


def execute_track(track_id: str, cnf_path: Path, mapping_path: Path, model_dict: Dict, graph_path: Path) -> Dict:
    suite = PrecisionOncologySolversSuite(cnf_path, mapping_path, model_dict)
    with open(mapping_path, "r", encoding="utf-8") as f:
        mapping = json.load(f)

    runs_dir = ROOT / "06_Results_and_Telemetry_Logs" / "solver_runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")

    if track_id == "1a":
        return suite.run_track_1a_minisat_standard()
    elif track_id == "1b":
        return suite.run_track_1b_minisat_safety()
    elif track_id == "2a":
        return suite.run_track_2a_cadical_standard()
    elif track_id == "2b":
        return suite.run_track_2b_cadical_safety()
    elif track_id == "3a":
        return suite.run_track_3a_glucose_standard()
    elif track_id == "3b":
        return suite.run_track_3b_glucose_safety()
    elif track_id == "4":
        # Track 4: Ablated Fly SNN (No GABA, no blocking clauses)
        run_name = f"run_{ts}_track4_ablated_fly_{cnf_path.stem}"
        cfg = OncologySolverConfig(
            max_steps=2000, seed=42, max_allowed_drugs=3,
            target_apoptosis=90.0, validation_noise=0.10,
            enable_gaba=False, enable_synergy_flips=False
        )
        logger = OncologyTelemetryLogger(base_log_dir=runs_dir, run_name=run_name, noise_percent=10.0)
        solver = FlyOncologySolver(
            cnf_path=cnf_path, mapping_path=mapping_path, model_dict=model_dict,
            graph_path=graph_path, cfg=cfg, logger=logger,
            pinned_vars=mapping.get("pinned_variables", {})
        )
        t0 = time.time()
        res_raw = solver.solve()
        elapsed = time.time() - t0
        return {
            "engine": "Ablated_Fly_SNN",
            "mode": "Zero_GABA_No_Blocking_Clauses",
            "status": res_raw.get("status"),
            "elapsed_seconds": round(elapsed, 4),
            "steps_taken": res_raw.get("steps_taken", 0),
            "active_drugs": res_raw.get("active_drugs", []),
            "drug_count": len(res_raw.get("active_drugs", [])),
            "cancer_kill_clean": res_raw.get("apoptosis_rate_clean", 0.0),
            "cancer_kill_noisy": res_raw.get("apoptosis_rate_noisy", 0.0),
            "normal_toxicity": res_raw.get("normal_toxicity", 0.0),
            "clinical_verdict": res_raw.get("safety_verdict", "N/A"),
            "rejection_reason": "Ablated baseline: vulnerable to motor instability and toxic traps"
        }
    elif track_id == "5":
        # Track 5: Full TIMO-v2 Fly SNN
        run_name = f"run_{ts}_track5_full_timov2_fly_{cnf_path.stem}"
        cfg = OncologySolverConfig(
            max_steps=2000, seed=42, max_allowed_drugs=3,
            target_apoptosis=90.0, validation_noise=0.10,
            enable_gaba=True, enable_synergy_flips=True
        )
        logger = OncologyTelemetryLogger(base_log_dir=runs_dir, run_name=run_name, noise_percent=10.0)
        solver = FlyOncologySolver(
            cnf_path=cnf_path, mapping_path=mapping_path, model_dict=model_dict,
            graph_path=graph_path, cfg=cfg, logger=logger,
            pinned_vars=mapping.get("pinned_variables", {})
        )
        t0 = time.time()
        res_raw = solver.solve()
        elapsed = time.time() - t0
        return {
            "engine": "TIMO-v2_Full_Fly_SNN",
            "mode": "Complete_Connectome_GABA_Safety_Atlas",
            "status": res_raw.get("status"),
            "elapsed_seconds": round(elapsed, 4),
            "steps_taken": res_raw.get("steps_taken", 0),
            "active_drugs": res_raw.get("active_drugs", []),
            "drug_count": len(res_raw.get("active_drugs", [])),
            "cancer_kill_clean": res_raw.get("apoptosis_rate_clean", 0.0),
            "cancer_kill_noisy": res_raw.get("apoptosis_rate_noisy", 0.0),
            "normal_toxicity": res_raw.get("normal_toxicity", 0.0),
            "clinical_verdict": res_raw.get("safety_verdict", "N/A"),
            "rejection_reason": "Verified Curative Attractor" if res_raw.get("status") == "biomedical_verified" else "Failed"
        }
    else:
        raise ValueError(f"Unknown track_id: {track_id}")


def run_all_tracks(target_path_str: str):
    target_p = Path(target_path_str)
    if not target_p.is_absolute():
        target_p = ROOT / target_p

    # If user provided a directory or a raw JSON patient profile
    if target_p.is_dir() or target_p.suffix.lower() == ".json":
        converter = ClinicalRawToCNFConverter(verbose=True)
        dataset_dir = target_p if target_p.is_dir() else target_p.parent
        already_converted, cnf_dir, cnf_files = converter.check_and_prepare_dataset(dataset_dir)
        if not cnf_files:
            raise FileNotFoundError(f"No CNF files available or generated in: {cnf_dir}")
        cnf_p = cnf_files[0]
        print(f"[BENCHMARK RUNNER] Selected CNF target: {cnf_p.name}")
    else:
        cnf_p = target_p

    map_p = cnf_p.with_suffix(".mapping.json")

    # Locate raw model
    with open(map_p, "r", encoding="utf-8") as f:
        mapping = json.load(f)
    model_name = mapping.get("model_name", "")

    # Find matching json model
    model_dict = None
    raw_dir = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "raw_models"
    for cand in raw_dir.glob("*.json"):
        with open(cand, "r", encoding="utf-8") as f:
            d = json.load(f)
            if d.get("name") == model_name or cand.stem in cnf_p.stem:
                model_dict = d
                break
    if not model_dict:
        # Fallback to unsolved_model.json
        with open(raw_dir / "unsolved_model.json", "r", encoding="utf-8") as f:
            model_dict = json.load(f)

    graph_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "connectome_tensor" / "graph_core.pt"

    tracks = ["1a", "1b", "2a", "2b", "3a", "3b", "4", "5"]
    track_names = {
        "1a": "Track 1a: MiniSat 2.2 (Standard CDCL)",
        "1b": "Track 1b: MiniSat 2.2 + Clinical Safety Rules",
        "2a": "Track 2a: CaDiCaL / Kissat (Standard CDCL)",
        "2b": "Track 2b: CaDiCaL / Kissat + Clinical Safety Rules",
        "3a": "Track 3a: Glucose 4.0 (Standard CDCL)",
        "3b": "Track 3b: Glucose 4.0 + Clinical Safety Rules",
        "4":  "Track 4:  Ablated Fly SNN (No GABA, No Blocking)",
        "5":  "Track 5:  Full TIMO-v2 Fly SNN (Connectome + GABA + Atlas)"
    }

    print("=" * 96)
    print("      UNIVERSAL 8-TRACK ONCOLOGY SOLVER BENCHMARK EXECUTION")
    print(f"      Benchmark File: {cnf_p.name}")
    print(f"      Cancer Network: {model_dict.get('name')}")
    print("=" * 96)

    results = []
    for tid in tracks:
        print(f"\n>>> Executing {track_names[tid]}...")
        res = execute_track(tid, cnf_p, map_p, model_dict, graph_path)
        res["track_id"] = tid
        res["track_label"] = track_names[tid]
        results.append(res)
        drugs = " + ".join(res.get("active_drugs", [])) or "None"
        print(f"    Verdict: {drugs} | Kill: {res.get('cancer_kill_noisy', 0.0)}% | Tox: {res.get('normal_toxicity', 0.0)}% | Status: {res.get('status')}")

    print("\n" + "=" * 96)
    print("                           FINAL 8-TRACK HEAD-TO-HEAD MATRIX")
    print("=" * 96)
    print(f"{'Track ID & Algorithm':<42} | {'Discovered Regimen':<24} | {'Kill %':<8} | {'Tox %':<7} | {'Status'}")
    print("-" * 96)
    for r in results:
        drugs = " + ".join(r.get("active_drugs", [])) or "None"
        ck = f"{r.get('cancer_kill_noisy', 0.0):.1f}%"
        nt = f"{r.get('normal_toxicity', 0.0):.1f}%"
        print(f"{r['track_label']:<42} | {drugs:<24} | {ck:<8} | {nt:<7} | {r.get('status')}")
    print("=" * 96)

    out_file = ROOT / "06_Results_and_Telemetry_Logs" / "solver_runs" / f"UNIVERSAL_8TRACK_MATRIX_{cnf_p.stem}.json"
    with open(out_file, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\n[✓] Complete 8-Track Matrix exported to: {out_file.name}")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        target_cnf = sys.argv[1]
    else:
        target_cnf = str(ROOT / "04_Connectome_and_Cancer_Benchmarks" / "prospective_unsolved_cancers" / "unsolved_pt01_dipg_h3k27m.cnf")
    run_all_tracks(target_cnf)
