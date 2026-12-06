#!/usr/bin/env python3
"""
Master Comparative Benchmark Runner: Drosophila Connectome SNN vs Global Baseline CDCL Engines.
Benchmarks:
1. Standard Glucose3 (Pure Propositional SAT / CDCL)
2. Constrained CDCL (Static Multi-Tissue Safety Clauses)
3. In-Loop Glucose3 (CDCL + Simulation Blocking Clauses)
4. Fly SNN (TIMO-v2 Biological Connectome)

Directly answers reviewer criticism and generates empirical comparison tables.
"""

import json
import os
import sys
import time
from datetime import datetime
from pathlib import Path

# Fix UTF-8 encoding
if hasattr(sys.stdout, "reconfigure"):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
        sys.stderr.reconfigure(encoding="utf-8")
    except Exception:
        pass

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from flyfly_oncology.baseline_solvers import PrecisionOncologySolversSuite as BaselineSolversSuite
from flyfly_oncology.fly_oncology_solver import FlyOncologySolver, OncologySolverConfig
from flyfly_oncology.telemetry_logger import OncologyTelemetryLogger


def run_comparative_suite(benchmark_choice: str = "dipg"):
    if benchmark_choice.lower() == "dipg":
        cnf_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "prospective_unsolved_cancers" / "unsolved_pt01_dipg_h3k27m.cnf"
        map_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "prospective_unsolved_cancers" / "unsolved_pt01_dipg_h3k27m.mapping.json"
        model_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "raw_models" / "unsolved_model.json"
        title = "Pediatric DIPG H3K27M (Unsolved Brainstem Glioma)"
    else:
        cnf_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "all_cancer_cohorts" / "cml_patients" / "cml_pt01_chronic_phase_bcr_abl1_imatinib_sensitive.cnf"
        map_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "all_cancer_cohorts" / "cml_patients" / "cml_pt01_chronic_phase_bcr_abl1_imatinib_sensitive.mapping.json"
        model_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "raw_models" / "cml_model.json"
        title = "CML BCR-ABL1 (Imatinib Gold Standard)"

    graph_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "connectome_tensor" / "graph_core.pt"

    with open(model_path, "r", encoding="utf-8") as f:
        model_dict = json.load(f)
    with open(map_path, "r", encoding="utf-8") as f:
        mapping = json.load(f)

    print("=" * 90)
    print("      HEAD-TO-HEAD SOLVER BENCHMARK: FLY SNN vs CURRENT WORLD BASELINE ENGINES")
    print(f"      Target: {title}")
    print(f"      Benchmark File: {cnf_path.name}")
    print(f"      Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 90)

    # Initialize Baseline Suite
    base_suite = BaselineSolversSuite(cnf_path, map_path, model_dict)

    # 1. Run Standard Glucose3
    print("\n[1/4] Running Standard Glucose3 (Pure CDCL SAT)...")
    res_glucose = base_suite.run_standard_glucose()
    print(f"      Result: {res_glucose['active_drugs']} | Cancer Kill: {res_glucose['cancer_kill_noisy']}% | Normal Tox: {res_glucose['normal_toxicity']}% | Status: {res_glucose['status']}")

    # 2. Run Constrained CDCL (Static Multi-Tissue Constraints)
    print("\n[2/4] Running Constrained CDCL (Static Multi-Tissue Safety Clauses)...")
    res_constrained = base_suite.run_constrained_static_cdcl()
    print(f"      Result: {res_constrained['active_drugs']} | Cancer Kill: {res_constrained['cancer_kill_noisy']}% | Normal Tox: {res_constrained['normal_toxicity']}% | Status: {res_constrained['status']}")

    # 3. Run In-Loop Glucose3 (Iterative CDCL + Blocking Clauses)
    print("\n[3/4] Running In-Loop Glucose3 (CDCL + Simulation Feedback)...")
    res_inloop = base_suite.run_inloop_glucose(max_restarts=50)
    print(f"      Result: {res_inloop['active_drugs']} | Cancer Kill: {res_inloop['cancer_kill_noisy']}% | Normal Tox: {res_inloop['normal_toxicity']}% | Status: {res_inloop['status']}")

    # 4. Run Fly SNN (TIMO-v2)
    print("\n[4/4] Running Drosophila Connectome SNN (TIMO-v2 Bi-Level Dynamic Search)...")
    runs_dir = ROOT / "06_Results_and_Telemetry_Logs" / "solver_runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_name = f"comparative_{benchmark_choice}_{ts}"

    cfg = OncologySolverConfig(
        max_steps=2000,
        seed=42,
        max_allowed_drugs=3,
        target_apoptosis=90.0,
        validation_noise=0.10,
        flip_ratio=0.20,
        enable_gaba=True,
        enable_synergy_flips=True
    )
    logger = OncologyTelemetryLogger(base_log_dir=runs_dir, run_name=run_name, noise_percent=10.0)
    solver = FlyOncologySolver(
        cnf_path=cnf_path,
        mapping_path=map_path,
        model_dict=model_dict,
        graph_path=graph_path,
        cfg=cfg,
        logger=logger,
        pinned_vars=mapping.get("pinned_variables", {})
    )
    t0 = time.time()
    res_fly_raw = solver.solve()
    elapsed_fly = time.time() - t0

    res_fly = {
        "engine": "TIMO-v2_Drosophila_SNN",
        "status": res_fly_raw.get("status"),
        "elapsed_seconds": round(elapsed_fly, 4),
        "steps_taken": res_fly_raw.get("steps_taken", 0),
        "active_drugs": res_fly_raw.get("active_drugs", []),
        "drug_count": len(res_fly_raw.get("active_drugs", [])),
        "cancer_kill_clean": res_fly_raw.get("apoptosis_rate_clean", 0.0),
        "cancer_kill_noisy": res_fly_raw.get("apoptosis_rate_noisy", 0.0),
        "normal_toxicity": res_fly_raw.get("normal_toxicity", 0.0),
        "clinical_verdict": res_fly_raw.get("safety_verdict", "N/A"),
        "blocking_clauses": res_fly_raw.get("blocking_clauses_count", 0)
    }

    print("\n" + "=" * 90)
    print("                     HEAD-TO-HEAD SOLVER RESULTS SUMMARY")
    print("=" * 90)
    print(f"{'Algorithm / Engine':<32} | {'Discovered Regimen':<24} | {'Cancer Kill':<11} | {'Normal Tox':<10} | {'Status'}")
    print("-" * 90)
    for r in [res_glucose, res_constrained, res_inloop, res_fly]:
        drugs_str = " + ".join(r.get("active_drugs", [])) or "None"
        ck = f"{r.get('cancer_kill_noisy', 0.0):.1f}%"
        nt = f"{r.get('normal_toxicity', 0.0):.1f}%"
        st = r.get("status", "N/A")
        print(f"{r['engine']:<32} | {drugs_str:<24} | {ck:<11} | {nt:<10} | {st}")
    print("=" * 90)

    # Save Comparative Report
    report_data = {
        "target": title,
        "benchmark_file": cnf_path.name,
        "timestamp": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "results": [res_glucose, res_constrained, res_inloop, res_fly]
    }
    out_json = runs_dir / "HEAD_TO_HEAD_SOLVER_COMPARISON.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report_data, f, indent=2)

    return report_data


if __name__ == "__main__":
    choice = sys.argv[1] if len(sys.argv) > 1 else "dipg"
    run_comparative_suite(choice)
