#!/usr/bin/env python3
"""
Chronic Myeloid Leukemia (CML) Landmark Benchmark Runner.
Executes the Drosophila Connectome SNN on the BCR-ABL1 / Imatinib clinical gold standard.
Enforces 10.0% physiological noise and the Pan-Human Whole-Body Cellular Safety Atlas.
Saves telemetry and comparative row directly to:
06_Results_and_Telemetry_Logs/solver_runs/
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

from flyfly_oncology.fly_oncology_solver import FlyOncologySolver, OncologySolverConfig
from flyfly_oncology.telemetry_logger import OncologyTelemetryLogger

def run_cml_benchmark():
    graph_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "connectome_tensor" / "graph_core.pt"
    if not graph_path.exists():
        graph_path = ROOT / "flyfly_sat" / "data" / "processed" / "graph_core.pt"

    patient_dir = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "all_cancer_cohorts" / "cml_patients"
    cnf_path = patient_dir / "cml_pt01_chronic_phase_bcr_abl1_imatinib_sensitive.cnf"
    mapping_path = patient_dir / "cml_pt01_chronic_phase_bcr_abl1_imatinib_sensitive.mapping.json"
    model_path = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "raw_models" / "cml_model.json"

    with open(model_path, "r", encoding="utf-8") as f:
        model_dict = json.load(f)

    with open(mapping_path, "r", encoding="utf-8") as f:
        mapping = json.load(f)

    runs_dir = ROOT / "06_Results_and_Telemetry_Logs" / "solver_runs"
    runs_dir.mkdir(parents=True, exist_ok=True)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_name = f"run_{timestamp}_cml_pt01_bcr_abl1_imatinib_noise10_seed42"

    print("=" * 84)
    print("      VIRTUAL DROSOPHILA SNN CLINICAL BENCHMARK: CML BCR-ABL1 (IMATINIB)")
    print(f"      Benchmark: {cnf_path.name}")
    print(f"      Timestamp: {timestamp} | Noise: 10.0% | Whole-Body Safety: ENFORCED")
    print("=" * 84)

    cfg = OncologySolverConfig(
        max_steps=5000,
        seed=42,
        max_allowed_drugs=3,
        target_apoptosis=95.0,
        validation_noise=0.10,
        flip_ratio=0.20,
        enable_gaba=True,
        enable_synergy_flips=True
    )

    logger = OncologyTelemetryLogger(
        base_log_dir=runs_dir,
        run_name=run_name,
        noise_percent=10.0
    )

    solver = FlyOncologySolver(
        cnf_path=cnf_path,
        mapping_path=mapping_path,
        model_dict=model_dict,
        graph_path=graph_path,
        cfg=cfg,
        logger=logger,
        pinned_vars=mapping.get("pinned_variables", {})
    )

    t0 = time.time()
    res = solver.solve()
    elapsed = time.time() - t0

    print("\n" + "=" * 84)
    print("                 CML BCR-ABL1 SNN BENCHMARK EXECUTION SUMMARY")
    print("=" * 84)
    print(f"Status:               {res.get('status', 'COMPLETED')}")
    print(f"Steps Taken:          {res.get('steps_taken', 0):,}")
    print(f"Elapsed Time:         {elapsed:.2f}s")
    print(f"Discovered Target(s): {res.get('active_drugs', [])}")
    print(f"Cancer Apoptosis:     {res.get('apoptosis_rate_noisy', 0.0):.1f}%")
    print(f"Normal Cell Toxicity: {res.get('normal_toxicity', 0.0):.1f}%")
    print(f"Clinical Verdict:     {res.get('safety_verdict', 'N/A')}")
    print("=" * 84)

    return res

if __name__ == "__main__":
    run_cml_benchmark()
