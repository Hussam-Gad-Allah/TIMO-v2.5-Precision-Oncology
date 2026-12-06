# Independent CellGemma (`google/cellgemma-e4b`) Cross-Validation Evidence

This directory provides **complete raw GPU execution logs, JSON gene-shift caches, SHA-256 integrity checksums, and deterministic reproduction scripts** for the external foundation-model cross-validation of **TIMO-v2.5 [4b]** (`n = 1,475` virtual patients across `59` cancer subtypes).

## Directory Layout
- `raw_logs/`
  - `cellgemma_tumor_perturbations_cache.json`: Exact Stage 1 + Stage 2 predictions (`+GENE/-GENE` and LFC) for all `49` K562 CRISPRi gene knockdowns and `39` A549 small-molecule SMILES drugs (`0.5 uM`).
  - `cellgemma_healthy_organ_cache.json`: Exact predictions for all `332` `(matched healthy HPA tissue x drug)` and 5-vital-organ sentinel evaluations using native `rpe1` and `parse` decoders.
  - `drug_smiles_verified.json`: Canonical RDKit-validated SMILES for all `39` oncology compounds.
  - `gpu_execution_stage1_tumor.log` & `gpu_execution_stage2_healthy.log`: Unedited workstation RTX 3090 execution logs recording timestamps, VRAM allocation (`14.40 GB`), and per-sample timings.
- `outputs/`
  - `timo_1475_cellgemma_full_validation.csv`: Case-by-case validation table across all `1,475` `[4b]` patient rows.
  - `timo_59_subtype_cellgemma_full_summary.csv`: Subtype-level summary across all `59` subtypes.
  - `CELLGEMMA_TIMO_1475_VALIDATION_REPORT.md`: Complete 5-vital-organ drug ranking and 59-subtype table.
- `scripts/`
  - Deterministic (`do_sample=False, temperature=0.0`) GPU execution and report-generation scripts.
- `SHA256SUMS.txt`: Cryptographic hashes for all committed logs, caches, tables, and scripts.

## Option A: Instant Reviewer Verification (CPU Only, < 3 Seconds)
Verify all SHA-256 hashes and recompute every statistic directly from the raw CellGemma caches:
```bash
python reproduce_cellgemma_validation.py
```

## Option B: Full Deterministic GPU Reproduction From Scratch (>= 24 GB VRAM)
1. Download open weights [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (`Apache 2.0`).
2. Download Human Protein Atlas normal consensus RNA [`rna_tissue_consensus.tsv.zip`](https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip).
3. Run:
```bash
export CELLGEMMA_MODEL_DIR=/path/to/cellgemma-e4b
export HPA_TISSUE_TSV=/path/to/rna_tissue_consensus.tsv
python reproduce_cellgemma_validation.py --run-gpu
```
