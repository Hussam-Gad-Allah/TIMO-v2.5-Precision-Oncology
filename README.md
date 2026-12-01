# TIMO-v2.5 Precision Oncology & Clinical Decision Support

**Whole-Body Safety-Gated Neuromorphic Search Over the *Drosophila* Connectome Decodes Non-Toxic Drug Combinations Across 59 Human Cancer Subtypes**

## Repository Structure
- `flyfly_oncology/` — Core `TIMO-v2.5` neuromorphic solver (`N = 23,214` neurons, `E = 2,552,344` synapses, 8 adaptive skills), `CoupledDualCellSimulator`, `PanHumanCellAtlas` (10 human organ systems, 54 GTEx tissues, 82 HPA cell lineages), and `study_runners/`.
- `08_Raw_Pan_Cancer_Clinical_Atlas/` — `1,475` patient-conditioned DIMACS 3-CNF formulations (`40–143` variables, `96–342` clauses) spanning `59` cancer subtypes across `32` primary cancer categories (`25` seeds `42..66` per subtype).
- `06_Results_and_Telemetry_Logs/` — Complete `11,800`-run 8-model benchmark matrix (`pan_cancer_8track_master_matrix.csv`, every row containing deterministic `seed`), `Shuffled Connectome` control (`n = 25`), and `Hyperparameter Sensitivity Sweep` (`n = 21`).
- `07_Scientific_Bibliography_and_Clinical_Index/` — Full CrossRef/PubMed index (`MASTER_SCIENTIFIC_BIBLIOGRAPHY_INDEX.md`) documenting primary cancer biology and clinical trial references.
- `Launch_Medical_Suite.bat` & `reproduce_manuscript_metrics.py` — Portable one-click execution & verification entrypoints (all paths relative; zero hardcoded drive assumptions).
- `../TIMO_v2_5_Medical_App/` — Standalone portable Clinical Decision Support System (`TIMO-v2.5 CDSS`) supporting `.maf`, `.vcf` (Illumina DRAGEN / GATK / SnpEff / VEP), RNA-seq `.csv/.tsv`, Sysmex/Roche blood-panel `.csv`, and `HL7 FHIR .json` ingestion with local `DGIdb 5.0` + `PubMed` SQLite KB (no fixed dosages).

## Reproducing Manuscript Results

### 1. Quick Verification (Recompute All Tables & Statistical Tests in ~3 Seconds)
```bash
pip install -r requirements.txt
python reproduce_manuscript_metrics.py
```
To also run a live single-patient `TIMO-v2.5` Track 4b verification solve (`seed=42`):
```bash
python reproduce_manuscript_metrics.py --verify-solver
```

### 2. Re-Running Benchmarks via `Launch_Medical_Suite.bat` or CLI
Launch the interactive Windows suite:
```bat
Launch_Medical_Suite.bat
```
Or run specific tracks / subsets deterministically on any OS (`Windows` / `Linux` / `macOS`):
```bash
# Test a 10-patient subset freshly on Full TIMO-v2.5 (Track 4b)
python flyfly_oncology/study_runners/run_master_pan_cancer_8track_batch.py --tracks 4b --limit 10 --seed 42 --fresh

# Full 8-track pan-cancer benchmark (note: omit --fresh to resume from cached CSV, pass --fresh to recompute from scratch)
python flyfly_oncology/study_runners/run_master_pan_cancer_8track_batch.py --tracks all --trajectories 5000 --noise 0.10 --max-drugs 2 --max-steps 100000 --max-restarts 100 --fresh
```

## Disclaimer
`TIMO-v2.5` and `TIMO-v2.5 CDSS` are pre-clinical hypothesis-generation and research decision-support tools. They do not prescribe fixed dosages or replace clinical judgment.
