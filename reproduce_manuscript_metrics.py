#!/usr/bin/env python3
"""
TIMO-v2.5 Manuscript Reproducibility & Audit Script
Recomputes all core cohort, Table 1, Table 2 (McNemar / Wilcoxon / Cliff's delta),
Shuffled Connectome, and Hyperparameter Sweep metrics directly from repository logs
and optionally executes a live single-patient TIMO-v2.5 verification solve (--verify-solver).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import binomtest, wilcoxon

ROOT = Path(__file__).resolve().parent
ATLAS_DIR = ROOT / "08_Raw_Pan_Cancer_Clinical_Atlas"
CSV_PATH = ROOT / "06_Results_and_Telemetry_Logs" / "master_batch_runs" / "pan_cancer_8track_master_matrix.csv"
REV_DIR = ROOT / "06_Results_and_Telemetry_Logs" / "reviewer_defense_experiments"


def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    """Computes Cliff's delta effect size (P(x > y) - P(x < y)) in O(n log n)."""
    xs = np.sort(x)
    ys = np.sort(y)
    gt = np.sum(np.searchsorted(ys, xs, side="left"))
    lt = np.sum(len(ys) - np.searchsorted(ys, xs, side="right"))
    return float(gt - lt) / float(len(x) * len(y))


def mcnemar_p(b: int, c: int) -> float:
    """Exact two-sided binomial McNemar p-value for discordant pairs (b, c)."""
    if b + c == 0:
        return 1.0
    return float(binomtest(min(b, c), b + c, 0.5).pvalue)


def audit_atlas() -> None:
    cnfs = list(ATLAS_DIR.rglob("*.cnf"))
    subtypes = {p.parents[1].name for p in cnfs}
    v_counts, c_counts = [], []
    for c in cnfs:
        with c.open("r", encoding="utf-8", errors="ignore") as f:
            for ln in f:
                if ln.startswith("p cnf "):
                    parts = ln.split()
                    v_counts.append(int(parts[2]))
                    c_counts.append(int(parts[3]))
                    break
    print(f"[Atlas Audit] Subtypes: {len(subtypes)} | Patient CNFs: {len(cnfs)} "
          f"| Vars: {min(v_counts)}-{max(v_counts)} | Clauses: {min(c_counts)}-{max(c_counts)}")


def audit_master_matrix() -> None:
    with CSV_PATH.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    missing_seeds = sum(1 for r in rows if not str(r.get("seed", "")).strip())
    seed_vals = sorted({int(r["seed"]) for r in rows})
    print(f"[Matrix Audit] Total rows: {len(rows):,} | Missing seeds: {missing_seeds} | Seed values: {seed_vals[0]}..{seed_vals[-1]} ({len(seed_vals)} distinct)")

    by_track = defaultdict(dict)
    for r in rows:
        key = (r["subtype_folder"], r["patient_id"])
        by_track[r["track_id"]][key] = r

    print("\n=== Table 1 Summary (11,800 Total Evaluations) ===")
    for tid in ["1a", "2a", "3a", "1b", "2b", "3b", "4a", "4b"]:
        sub = list(by_track[tid].values())
        if tid in ("1a", "2a", "3a"):
            passed = sum(1 for r in sub if float(r["cancer_kill_noisy"]) >= 95.0 and float(r["normal_toxicity"]) == 0.0)
        else:
            passed = sum(1 for r in sub if r["status"] == "biomedical_verified")
        clean = statistics.mean(float(r["cancer_kill_clean"]) for r in sub)
        noisy = statistics.mean(float(r["cancer_kill_noisy"]) for r in sub)
        tox = statistics.mean(float(r["normal_toxicity"]) for r in sub)
        imm = statistics.mean(float(r["resistance_immunity_pct"]) for r in sub)
        t_mean = statistics.mean(float(r["elapsed_seconds"]) for r in sub)
        t_med = statistics.median(float(r["elapsed_seconds"]) for r in sub)
        print(f"  [{tid}] Verified/Safe: {passed:4d}/1475 ({100*passed/1475:5.2f}%) | Clean: {clean:6.2f}% | "
              f"Noisy: {noisy:5.2f}% | Tox: {tox:5.2f}% | Imm: {imm:5.2f}% | Time: {t_mean:5.2f}s / {t_med:4.2f}s")

    print("\n=== Table 2 Paired Statistical Checks vs Full TIMO-v2.5 [4b] (Bonferroni alpha = 7.14e-3) ===")
    keys = sorted(by_track["4b"].keys())
    imm_4b = np.array([float(by_track["4b"][k]["resistance_immunity_pct"]) for k in keys])
    kill_4b = np.array([float(by_track["4b"][k]["cancer_kill_noisy"]) for k in keys])
    tox_4b = np.array([float(by_track["4b"][k]["normal_toxicity"]) for k in keys])
    pass_4b = np.array([by_track["4b"][k]["status"] == "biomedical_verified" for k in keys])

    for tid in ["1a", "2a", "3a", "1b", "2b", "3b", "4a"]:
        imm_o = np.array([float(by_track[tid][k]["resistance_immunity_pct"]) for k in keys])
        kill_o = np.array([float(by_track[tid][k]["cancer_kill_noisy"]) for k in keys])
        tox_o = np.array([float(by_track[tid][k]["normal_toxicity"]) for k in keys])
        if tid in ("1a", "2a", "3a"):
            pass_o = np.array([float(by_track[tid][k]["cancer_kill_noisy"]) >= 95.0 and float(by_track[tid][k]["normal_toxicity"]) == 0.0 for k in keys])
        else:
            pass_o = np.array([by_track[tid][k]["status"] == "biomedical_verified" for k in keys])

        b = int(np.sum(pass_4b & ~pass_o))
        c = int(np.sum(~pass_4b & pass_o))
        _, p_imm = wilcoxon(imm_4b, imm_o)
        delta_imm = cliffs_delta(imm_4b, imm_o)
        print(f"  4b vs {tid}: McNemar {b}/{c} (p={mcnemar_p(b, c):.2e}) | "
              f"Imm +{np.mean(imm_4b - imm_o):5.2f}% (Wilcoxon p={p_imm:.2e}, Cliff d={delta_imm:+.3f}) | "
              f"Kill {np.mean(kill_4b - kill_o):+6.2f}% | Tox {np.mean(tox_4b - tox_o):+6.2f}%")

    # Shuffled connectome summary (exact subtype-matched pairing against Track 4b)
    shuf_p = REV_DIR / "shuffled_connectome" / "shuffled_connectome_results.csv"
    if shuf_p.exists():
        shuf_sub_map = {
            "SOLVED_HCC_Atezo": "SOLVED_HCC_Atezolizumab_Bevacizumab_Sensitive",
            "UNRES_HCC_CTNNB1": "UNRESOLVED_HCC_CTNNB1_Beta_Catenin_Mutant_Immune_Exclusion",
            "SOLVED_CHOL_FGFR2": "SOLVED_CHOL_FGFR2_Fusion_Pemigatinib_Sensitive",
            "UNRES_CHOL_KRAS": "UNRESOLVED_CHOL_KRAS_TP53_CoMutated_Refractory",
            "UNRES_Medullo_MYC": "UNRESOLVED_Medulloblastoma_Group3_MYC_Amplified",
        }
        s_rows = list(csv.DictReader(shuf_p.open("r", encoding="utf-8")))
        shuf_steps = [int(r["steps_taken"]) for r in s_rows]
        by_exact_4b = {
            (r["subtype_folder"], r["patient_id"], int(r["seed"])): r
            for r in by_track["4b"].values()
        }
        real_steps = [
            int(by_exact_4b[(shuf_sub_map.get(r["subtype"], r["subtype"]), r["patient_id"], int(r["seed"]))]["steps_taken"])
            for r in s_rows
            if (shuf_sub_map.get(r["subtype"], r["subtype"]), r["patient_id"], int(r["seed"])) in by_exact_4b
        ]
        if real_steps:
            overhead = 100.0 * (statistics.mean(shuf_steps) - statistics.mean(real_steps)) / statistics.mean(real_steps)
            print(f"\n[Shuffled Connectome Control] n={len(s_rows)} | Real mean steps={statistics.mean(real_steps):.1f} "
                  f"vs Shuffled={statistics.mean(shuf_steps):.1f} (+{overhead:.1f}% step overhead)")

    # Hyperparameter sensitivity summary
    hp_p = REV_DIR / "hyperparam_sweep" / "hyperparam_sweep_results.csv"
    if hp_p.exists():
        hp_rows = list(csv.DictReader(hp_p.open("r", encoding="utf-8")))
        hp_ok = sum(1 for r in hp_rows if r.get("status") == "biomedical_verified" and float(r.get("normal_tox", 1.0)) == 0.0)
        print(f"[Hyperparameter Sweep] Verified safe: {hp_ok}/{len(hp_rows)}")


def verify_live_solver() -> None:
    sys.path.insert(0, str(ROOT))
    from flyfly_oncology.study_runners.run_master_pan_cancer_8track_batch import execute_patient_on_track

    pt_dir = ATLAS_DIR / "15_Acute_Myeloid_Leukemia_AML" / "UNRESOLVED_AML_FLT3_ITD_Gilteritinib_Resistant" / "cnf"
    cnf_p = sorted(pt_dir.glob("*.cnf"))[0]
    map_p = cnf_p.with_suffix(".mapping.json")
    model_name = json.loads(map_p.read_text(encoding="utf-8")).get("model_name", "")
    raw_dir = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "raw_models"
    model_dict = None
    for cand in sorted(raw_dir.glob("*.json")):
        d = json.loads(cand.read_text(encoding="utf-8"))
        if isinstance(d, dict) and d.get("name") == model_name:
            model_dict = d
            break
    if model_dict is None:
        model_dict = json.loads((raw_dir / "aml_palma2021.json").read_text(encoding="utf-8"))
    print(f"\n[Live Verification Solve] Running TIMO-v2.5 (Track 4b) on {cnf_p.name} (seed=42)...")
    res = execute_patient_on_track(
        track_id="4b",
        cnf_p=cnf_p,
        map_p=map_p,
        model_dict=model_dict,
        primary_cancer="15_Acute_Myeloid_Leukemia_AML",
        subtype_folder="UNRESOLVED_AML_FLT3_ITD_Gilteritinib_Resistant",
        patient_id=cnf_p.stem,
        n_trajectories=5000,
        noise_prob=0.10,
        max_drugs=2,
        max_steps=100000,
        seed=42,
    )
    print(f"  Result: status={res['status']} | drugs={res['active_drugs']} | "
          f"noisy_kill={res['cancer_kill_noisy']}% | normal_tox={res['normal_toxicity']}% | steps={res['steps_taken']}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce TIMO-v2.5 manuscript statistics and optionally verify live solver.")
    parser.add_argument("--verify-solver", action="store_true", help="Execute a live deterministic 1-patient TIMO-v2.5 solve.")
    args = parser.parse_args()
    audit_atlas()
    audit_master_matrix()
    if args.verify_solver:
        verify_live_solver()


if __name__ == "__main__":
    main()
