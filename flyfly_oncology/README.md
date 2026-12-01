# flyfly_oncology: Neuromorphic Connectome Oncology Library
**Drosophila melanogaster Whole-Brain SNN Solver for Cancer Attractor Eradication**

---

## 1. Architecture Overview (الهيكل البرمجي للحزمة)
This package is the underlying algorithmic engine powering the TIMO-v2 precision oncology platform. It couples a 23,214-neuron spiking neural network (SNN) derived from the whole-brain *Drosophila* connectome (FlyWire FAFB v783) with asynchronous Boolean regulatory networks.

```
flyfly_oncology/
├── __init__.py                         # Clean package export interface
├── fly_oncology_solver.py              # Core neuromorphic connectome SNN solver
├── temporal_cell_simulator.py          # Asynchronous Monte Carlo cellular simulator (GAUS)
├── coupled_dual_simulator.py           # Parallel Cancer vs Normal-Tissue safety evaluator
├── normal_tissue_grn_generator.py      # Wild-type tissue counterpart generator
├── clinical_lab_parser.py              # Universal blood test parser (Sysmex, Roche, Mindray)
├── telemetry_logger.py                 # Telemetry stream writer (saved to 06_Results_and_Telemetry_Logs)
├── master_ledger.py                    # Official 19 literature benchmarks ledger updater
├── oncology_analysis.py                # Statistical analysis and convergence plotting
├── tseitin_cnf_encoder.py              # Boolean Tseitin logic transformation engine
│
├── generators/                         # Offline benchmark and patient cohort generators
│   └── (17 generator scripts for Pan-Cancer cohorts & synthetic patients)
│
├── study_runners/                      # Legacy individual lineage runners
│   └── (24 standalone lineage-specific runners integrated into master launcher)
│
├── citations_and_literature/           # Citations, BibTeX records, and data downloaders
│   ├── CITATIONS_LEDGER.md             # Complete reference registry
│   └── references.bib                  # BibTeX bibliography for academic papers
│
└── data/                               # Secondary fallback data assets (connectome & raw models)
```

---

## 2. Public API Usage

```python
from flyfly_oncology import (
    FlyOncologySolver,
    OncologySolverConfig,
    CoupledDualCellSimulator,
    NormalTissueGRNGenerator,
    ClinicalLabParser
)

# 1. Initialize solver with patient CNF
solver = FlyOncologySolver(
    cnf_path="04_Connectome_and_Cancer_Benchmarks/prospective_unsolved_cancers/unsolved_pt01_dipg_h3k27m.cnf"
)
result = solver.solve()

# 2. Evaluate dual-cell safety & Therapeutic Index
wt_model = NormalTissueGRNGenerator.generate_wildtype_counterpart(cancer_model)
dual_sim = CoupledDualCellSimulator(cancer_model, wt_model)
safety = dual_sim.validate_coupled(result["active_drugs"])
print(f"Cancer Apoptosis: {safety['cancer_apoptosis_noisy']}%")
print(f"Normal Toxicity: {safety['normal_toxicity_noisy']}%")
print(f"Therapeutic Index: {safety['therapeutic_index']}")
```
