# 06_Results_and_Telemetry_Logs: Master Empirical Outputs & Unified Ledgers
**Single Source of Truth for All Telemetry Logs, Comparative JSONs, and Clinical Prescriptions**

---

## 1. Unified Directory Architecture (الهيكل الموحد للسجلات)
This directory is the sole, consolidated destination for all empirical outputs, telemetry streams, and comparative data ledgers generated across the entire TIMO-v2 software suite.

```
06_Results_and_Telemetry_Logs/
├── solver_runs/                  # Interactive Solver & Multi-Noise Sweep runs (run_oncology_master.py)
├── ablation_swarm_logs/          # 5-Fly Swarm Parameter Ablation dumps (MultiFlySwarmBenchmark)
├── clinical_reports/             # Executive Clinical Prescription Reports & Ingested Lab Summaries
├── ground_truth_master/          # The 19 Published Ground-Truth Master Ledgers (MD, CSV, JSON)
├── archived_october_runs/        # Historical multi-noise sweep runs from previous benchmarking sessions
└── README.md                     # This documentation map
```

---

## 2. Subdirectories & Data Artifacts

### A. `solver_runs/`
* **Purpose:** Stores individual session folders generated whenever the user runs Option `[1]` from `Launch_Medical_Suite.bat`.
* **Key Artifacts per Run:**
  - `01_inputs_and_config_manifest.json`: Configuration, CNF specs, seed, and solver parameters.
  - `02_brain_state_timeseries.parquet` / `.jsonl`: Full 23,214-neuron spiking trajectory for 3D visualization.
  - `03_asynchronous_temporal_verification.json` / `.csv`: Exact cellular Monte Carlo trajectory survival rates.
  - `04_final_biomedical_solution.json`: Discovered synergistic drug combinations.
  - `05_executive_experiment_report.md`: Formatted medical oncology report with Therapeutic Index.
  - `summary.json`: Atomic run summary for automated ledger compilation.

### B. `ablation_swarm_logs/`
* **Purpose:** Stores the 5-Fly Swarm Ablation and SOTA Baselines comparison data.
* **Key Artifacts:**
  - `swarm_ablation_summary.json`: Complete comparison of Fly 1 (Gold Standard), Fly 2 (Zero GABA), Fly 3 (High GABA), Fly 4 (No-Good Ablated), and Fly 5 (Scrambled Connectome).
  - `baselines_comparison_summary.json`: Head-to-Head evaluation against Random Search and Genetic Algorithm under identical 30-candidate budgets.

### C. `clinical_reports/`
* **Purpose:** Clinical decision support reports derived from blood analyzer ingestion (Sysmex, Roche Cobas, Mindray).

### D. `ground_truth_master/`
* **Purpose:** Verified master scientific ledgers tracking the 19 ground-truth literature targets (Saadatpour 2011, Palma 2021).
* **Key Artifacts:**
  - `GROUND_TRUTH_19_EXPERIMENTS_LOG.md`
  - `GROUND_TRUTH_19_EXPERIMENTS_LOG.csv`
  - `ground_truth_19_master.json`

### E. `archived_october_runs/`
* **Purpose:** Archived multi-tier noise sweeps (2%, 5%, 10%, 18%) preserved for complete historical reproducibility.
