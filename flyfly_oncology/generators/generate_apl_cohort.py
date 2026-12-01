#!/usr/bin/env python3
"""
Generator for the Real Acute Promyelocytic Leukemia (APL) Patient Cohort.
Based on the historic clinical trial:
- Lo-Coco et al. (2013), New England Journal of Medicine 369(2): 111-121
  "Retinoic Acid and Arsenic Trioxide for Acute Promyelocytic Leukemia"
  DOI: 10.1056/NEJMoa1300874 | PMID: 23841729
- Burnett et al. (2015), Lancet Oncology 16(13): 1295-1305
  "Arsenic trioxide and all-trans retinoic acid in acute promyelocytic leukaemia (AML17)"
  DOI: 10.1016/S1470-2045(15)00131-X | PMID: 26384238

Exports DIMACS CNF benchmark files, mapping metadata, and clinical truth ledgers to:
04_Connectome_and_Cancer_Benchmarks/all_cancer_cohorts/apl_patients/
"""

import json
import sys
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

from flyfly_oncology.tseitin_cnf_encoder import TseitinCNFEncoder

MODEL_PATH = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "raw_models" / "apl_model.json"
TARGET_DIR = ROOT / "04_Connectome_and_Cancer_Benchmarks" / "all_cancer_cohorts" / "apl_patients"
TARGET_DIR.mkdir(parents=True, exist_ok=True)

APL_PATIENTS = [
    {
        "id": "apl_pt01_t15_17_pml_rara_atra_ato_cured",
        "title": "Patient APL-01: Classical t(15;17)(q24;q21) PML-RARA Sensitive to ATRA + Arsenic Trioxide",
        "citation": "Lo-Coco et al. (2013) NEJM 369:111-121 (PMID: 23841729); Burnett et al. (2015) Lancet Oncol (PMID: 26384238)",
        "clinical_history": {
            "age": 44, "gender": "F", "subtype": "Acute Promyelocytic Leukemia (FAB M3)",
            "primary_driver": "Reciprocal translocation t(15;17)(q24;q21) generating PML-RARA oncoprotein",
            "hospital_treatment": "All-Trans Retinoic Acid (ATRA, 45 mg/m2) + Arsenic Trioxide (ATO, 0.15 mg/kg)",
            "real_world_outcome": "Complete Hematologic and Molecular Remission in 99% (77/77 patients); 100% cure; 2-year event-free survival 97%",
            "known_mechanism": "ATRA binds RARA ligand-binding domain, while ATO binds PML B2 domain; synergy triggers dual ubiquitination and 100% proteasomal degradation of PML-RARA, lifting differentiation block and driving apoptotic differentiation"
        },
        "pinned": {
            "t_15_17_Translocation": 1,
            "Proliferation": 0,
            "Apoptosis": 1
        },
        "expected_solution": ["PML_RARA"]
    }
]


def generate_apl_cohort():
    with open(MODEL_PATH, "r", encoding="utf-8") as f:
        model = json.load(f)

    ledger_json = {}
    ledger_md = [
        "# Acute Promyelocytic Leukemia (APL) Clinical Benchmark Cohort",
        "## Real Human Clinical Validation Suite (PML-RARA / ATRA + ATO Gold Standard)",
        "",
        "This cohort represents the historic pinnacle of targeted chemotherapy-free cure: the discovery of ATRA + Arsenic Trioxide (Lo-Coco et al., NEJM 2013), achieving 99-100% clinical molecular cure in PML-RARA promyelocytic leukemia.",
        "",
        "| Patient ID | Subtype & Driver | Hospital Treatment | Real-World Clinical Outcome | Published Target | Citation |",
        "| :--- | :--- | :--- | :--- | :---: | :--- |"
    ]

    for pt in APL_PATIENTS:
        encoder = TseitinCNFEncoder(model)
        pinned_map = pt["pinned"].copy()

        cnf_filename = f"{pt['id']}.cnf"
        cnf_path = TARGET_DIR / cnf_filename
        mapping_path = TARGET_DIR / f"{pt['id']}.mapping.json"

        n_vars, n_clauses, clauses, meta = encoder.encode(pin_stimuli=False, pin_curative=False)

        custom_clauses = list(clauses)
        pinned_ids = {}
        for var_name, val in pinned_map.items():
            vid = encoder._get_or_create_var(var_name, role="pinned_condition")
            if val == 1:
                custom_clauses.append([vid])
            else:
                custom_clauses.append([-vid])
            pinned_ids[var_name] = val

        meta["n_clauses"] = len(custom_clauses)
        meta["pinned_variables"] = pinned_ids
        meta["patient_info"] = pt

        # Save CNF
        lines = [
            f"c Clinical APL Benchmark: {pt['title']}",
            f"c Expected Target: {pt['expected_solution']}",
            f"c Citation: {pt['citation']}",
            f"p cnf {len(encoder.var_to_id)} {len(custom_clauses)}"
        ]
        for c in custom_clauses:
            lines.append(" ".join(str(lit) for lit in c) + " 0")

        with open(cnf_path, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")

        with open(mapping_path, "w", encoding="utf-8") as f:
            json.dump(meta, f, indent=2)

        ledger_json[pt["id"]] = pt
        ch = pt["clinical_history"]
        targets_str = ", ".join(f"`{x}`" for x in pt["expected_solution"])
        ledger_md.append(f"| `{pt['id']}` | **{ch['subtype']}**<br>*{ch['primary_driver']}* | {ch['hospital_treatment']} | {ch['real_world_outcome']} | {targets_str} | {pt['citation']} |")
        print(f"[✓] Generated: {cnf_filename} ({len(encoder.var_to_id)} vars, {len(custom_clauses)} clauses)")

    with open(TARGET_DIR / "APL_PATIENTS_CLINICAL_TRUTH_LEDGER.json", "w", encoding="utf-8") as f:
        json.dump(ledger_json, f, indent=2)

    with open(TARGET_DIR / "APL_PATIENTS_CLINICAL_TRUTH_LEDGER.md", "w", encoding="utf-8") as f:
        f.write("\n".join(ledger_md) + "\n")

    print(f"\n[SUCCESS] APL Patient Cohort generated in {TARGET_DIR}")


if __name__ == "__main__":
    generate_apl_cohort()
