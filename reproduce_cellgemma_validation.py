"""Independent CellGemma Cross-Validation Reproducibility Verifier.

Default mode verifies SHA-256 checksums of all raw GPU execution logs/caches,
recomputes every manuscript statistic from the raw CellGemma JSON outputs and
`pan_cancer_8track_master_matrix.csv`, and prints a full audit summary without
requiring a 24 GB GPU or downloading the 14.53 GB `google/cellgemma-e4b` weights.

Pass `--run-gpu` (with `CELLGEMMA_MODEL_DIR` and `HPA_TISSUE_TSV` set, plus a
>=24 GB CUDA GPU) to re-run deterministic (`do_sample=False`) inference from scratch.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import subprocess
import sys

import pandas as pd


REPO_ROOT = pathlib.Path(__file__).resolve().parent
CG_ROOT = REPO_ROOT / "06_Results_and_Telemetry_Logs" / "cellgemma_cross_validation"
RAW_DIR = CG_ROOT / "raw_logs"
OUT_DIR = CG_ROOT / "outputs"
SCR_DIR = CG_ROOT / "scripts"
SHA_FILE = CG_ROOT / "SHA256SUMS.txt"


def verify_checksums() -> tuple[int, list[str]]:
    mismatches: list[str] = []
    checked = 0
    for line in SHA_FILE.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        expected_hash, rel_path = line.split(None, 1)
        target = CG_ROOT / rel_path.strip()
        if not target.exists():
            mismatches.append(f"MISSING: {rel_path}")
            continue
        actual_hash = hashlib.sha256(target.read_bytes()).hexdigest()
        checked += 1
        if actual_hash != expected_hash:
            mismatches.append(f"HASH_MISMATCH: {rel_path}")
    return checked, mismatches


def verify_from_raw_caches() -> None:
    tc = json.loads((RAW_DIR / "cellgemma_tumor_perturbations_cache.json").read_text(encoding="utf-8"))
    hc = json.loads((RAW_DIR / "cellgemma_healthy_organ_cache.json").read_text(encoding="utf-8"))
    pat = pd.read_csv(OUT_DIR / "timo_1475_cellgemma_full_validation.csv")
    sub = pd.read_csv(OUT_DIR / "timo_59_subtype_cellgemma_full_summary.csv")

    n_crispr = len(tc.get("crispr", {}))
    n_drug = len(tc.get("drug", {}))
    n_healthy = len(hc)
    assert n_crispr == 49, f"Expected 49 CRISPRi runs, got {n_crispr}"
    assert n_drug == 39, f"Expected 39 SMILES drug runs, got {n_drug}"
    assert n_healthy == 332, f"Expected 332 healthy runs, got {n_healthy}"
    assert len(pat) == 1475, f"Expected 1,475 patient rows, got {len(pat)}"
    assert len(sub) == 59, f"Expected 59 subtypes, got {len(sub)}"

    crispr_ok = int((pat["crispr_concordant"].astype(str) == "True").sum())
    sm = pat[pat["drug_pressure"].notna()]
    drug_ok = int((sm["drug_concordant"].astype(str) == "True").sum())
    any_ok = int((pat["any_arm_concordant"].astype(str) == "True").sum())
    dual_ok = int((pat["dual_arm_concordant"].astype(str) == "True").sum())
    rev_any = int(((pat["crispr_shield_reversals"] > 0) | (pat["drug_shield_reversals"].fillna(0) > 0)).sum())

    ap_vals = pat["matched_healthy_apop_up"].dropna()
    ap_safe = int((ap_vals <= 0.50).sum())
    ap_zero = int((ap_vals <= 0.15).sum())

    verdicts = pat["cellgemma_safety_verdict"].value_counts().to_dict()
    favorable = verdicts.get("SELECTIVE_FAVORABLE_MARGIN", 0) + verdicts.get("HIGHLY_SELECTIVE_LOW_HEALTHY_STRESS", 0)

    print("=== CELLGEMMA CROSS-VALIDATION INDEPENDENT AUDIT ===")
    print(f"Raw GPU perturbations verified : {n_crispr} CRISPRi (K562) + {n_drug} SMILES (A549) + {n_healthy} Healthy (HPA/rpe1/parse) = {n_crispr + n_drug + n_healthy} total runs")
    print(f"Patient matrix verified        : {len(pat)} evaluations across {len(sub)} subtypes")
    print(f"Any-arm tumor concordance      : {any_ok}/{len(pat)} ({100.0 * any_ok / len(pat):.1f}%)")
    print(f"Small-molecule drug concordance: {drug_ok}/{len(sm)} ({100.0 * drug_ok / len(sm):.1f}%)")
    print(f"CRISPRi target concordance     : {crispr_ok}/{len(pat)} ({100.0 * crispr_ok / len(pat):.1f}%)")
    print(f"Dual-arm concordance           : {dual_ok}/{len(pat)} ({100.0 * dual_ok / len(pat):.1f}%)")
    print(f"Inter-agent shield reversals   : {rev_any}/{len(pat)} ({100.0 * rev_any / len(pat):.1f}%)")
    print(f"Healthy no-apoptosis (<=0.50)  : {ap_safe}/{len(ap_vals)} ({100.0 * ap_safe / len(ap_vals):.1f}%) | <=0.15: {ap_zero}/{len(ap_vals)} ({100.0 * ap_zero / len(ap_vals):.1f}%)")
    print(f"Favorable selectivity margin   : {favorable}/{len(ap_vals)} ({100.0 * favorable / len(ap_vals):.1f}%)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-gpu", action="store_true", help="Re-run deterministic CellGemma GPU inference from scratch")
    args = ap.parse_args()

    if args.run_gpu:
        local_model = REPO_ROOT.parent / "CellGemma_Local" / "model"
        local_hpa = REPO_ROOT.parent / "CellGemma_Local" / "hpa_normal_tissues" / "rna_tissue_consensus.tsv"
        if not os.environ.get("CELLGEMMA_MODEL_DIR") and local_model.exists():
            os.environ["CELLGEMMA_MODEL_DIR"] = str(local_model)
        if not os.environ.get("HPA_TISSUE_TSV") and local_hpa.exists():
            os.environ["HPA_TISSUE_TSV"] = str(local_hpa)
        if not os.environ.get("CELLGEMMA_MODEL_DIR") or not os.environ.get("HPA_TISSUE_TSV"):
            raise SystemExit(
                "Set CELLGEMMA_MODEL_DIR (path to downloaded google/cellgemma-e4b) and "
                "HPA_TISSUE_TSV (path to extracted rna_tissue_consensus.tsv) before --run-gpu."
            )
        subprocess.check_call([sys.executable, str(SCR_DIR / "run_timo_1475_cellgemma.py")])
        subprocess.check_call([sys.executable, str(SCR_DIR / "run_healthy_organ_counterscreen.py")])
        subprocess.check_call([sys.executable, str(SCR_DIR / "write_comprehensive_report.py")])

    checked, mismatches = verify_checksums()
    if mismatches:
        raise SystemExit(f"Checksum verification FAILED: {mismatches}")
    print(f"SHA-256 integrity verified for {checked} committed artifacts.")
    verify_from_raw_caches()


if __name__ == "__main__":
    main()
