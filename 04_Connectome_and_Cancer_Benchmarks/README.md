# 04_Connectome_and_Cancer_Benchmarks: Connectome & Disease Benchmarks
**Biological Connectomic Tensor and 12 Lethal/Orphan Cancer Models**

---

## Folder Overview
This directory houses the anatomical Drosophila connectome graph tensor and the mathematical Conjunctive Normal Form (3-CNF) benchmark files representing patient cancer networks.

## Subdirectories Description
1. **`connectome_tensor/`**
   - **`graph_core.pt`**: The official reconstructed core sub-circuit of the adult female *Drosophila melanogaster* brain (FlyWire FAFB v783; Schlegel et al., *Nature* 2024; Dorkenwald et al., *Nature* 2024).
   - *Dimensions:* 23,214 biological neurons and 2,552,344 directed chemical synapses in CSR sparse PyTorch tensor format (~42 MB).
   - *Neuropils:* Encompasses Antennal Lobes (AL), Mushroom Body Kenyon cells (MB), Central Complex navigation hubs (CX), and Descending Motor Neurons (DNs).

2. **`prospective_unsolved_cancers/`**
   - Houses DIMACS `.cnf`, `.mapping.json`, and `.profile.json` files for 12 lethal, treatment-refractory human malignancies lacking curative systemic therapies:
     * `unsolved_pt01`: Diffuse Intrinsic Pontine Glioma (DIPG / H3K27M).
     * `unsolved_pt02`: Malignant Rhabdoid Tumor (MRT / SMARCB1-null).
     * `unsolved_pt03`: Metastatic Ewing Sarcoma (EWSR1-FLI1).
     * `unsolved_pt04`: Fusion-Positive Alveolar Rhabdomyosarcoma (FP-ARMS).
     * `unsolved_pt05`: Fibrolamellar Hepatocellular Carcinoma (FL-HCC).
     * `unsolved_pt06`: Adenoid Cystic Carcinoma (ACC / MYB-NFIB).
     * `unsolved_pt07`: NUT Carcinoma (BRD4-NUTM1).
     * `unsolved_pt08`: Malignant Peripheral Nerve Sheath Tumor (MPNST).
     * `unsolved_pt09`: Metastatic Uveal Melanoma (mUVM / GNAQ-BAP1).
     * `unsolved_pt10`: Sarcomatoid Mesothelioma (MPM).
     * `unsolved_pt11`: Desmoplastic Small Round Cell Tumor (DSRCT).
     * `unsolved_pt12`: Skull-Base Clival Chordoma (TBXT).

3. **`raw_models/`**
   - **`unsolved_model.json`**: Master specification containing explicit Boolean rules, stimuli, and druggable target lists for all 12 cancer lineages.
