# 03_Clinical_Data_and_Parser: Hospital & Laboratory Ingestion Engine
**Universal Adapter for Blood Analyzers, Targeted NGS Panels (`.vcf`/`.maf`), RNA-seq Matrices, and HL7 FHIR**

---

## Folder Overview
This module bridges clinical hospital diagnostics with the TIMO-v2.5 3-CNF neuromorphic solver (answering Reviewer 1, Point 5). It converts standardized pathology, hematology, and sequencing exports into conditioned Boolean network pins and DIMACS 3-CNF constraints.

## Supported Clinical Data Formats
1. **Blood & Cytokine Analyzers (`.csv` / `.xlsx`):** Sysmex, Beckman Coulter, Roche Cobas, Mindray, Abbott via ASTM / HL7 / LOINC aliases (`WBC`, `Blasts %`, `Platelets`, `IL-15`, `LDH`, `Ferritin`, `S1P`).
2. **Somatic Sequencing Panels (`.maf` / `.vcf`):** FoundationOne / MSK-IMPACT / TCGA MAF and VCF v4.x (`EGFR L858R/T790M/C797S`, `KRAS G12D/C/V`, `BCR-ABL1 T315I`, `TP53`, `FLT3-ITD`, `VAF`).
3. **Transcriptomic Expression (`.tsv` / `.csv`):** RNA-seq TPM or $z$-score overexpression thresholds (`MET`, `HER2`, `MYC`, `PD-L1`, `BCL2`).
4. **Interoperable EHR Bundles (`.json`):** HL7 FHIR Genomics (`DiagnosticReport`, `MolecularSequence`) and native TIMO clinical JSON.

## Files Description
1. **`clinical_lab_parser.py`** — LOINC-aligned hematology, cytokine, and blood biomarker parser with normal clinical cutoffs.
2. **`hospital_ngs_adapter.py`** — Format auto-detector and universal `HospitalNGSAdapter` uniting `.vcf`, `.maf`, `.csv`/`.tsv`, and FHIR `.json` inputs, plus `build_conditioned_cnf()` to encode patient-specific 3-CNF formulas via `clinical_raw_to_cnf_converter.py`.
3. **`sample_patient_blood_test.csv`** — Verified blood analyzer & molecular marker test export.
4. **`sample_patient_nsclc_ngs.maf`** — Standard somatic MAF sample (`EGFR L858R + T790M + TP53`) for immediate Molecular Tumor Board testing.
