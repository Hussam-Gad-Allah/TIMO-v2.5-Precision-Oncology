# TIMO-v2.5 Reviewer Defense & Validation Report (`BIB-26-2627`)

Generated from live experimental runs on `2026-11-29`.

---

## 1. Shuffled Connectome Control Experiment (Response to Reviewer 3 #1)

**Design:** Compared the real FlyWire Drosophila connectome (`N=23,214`, `E=2,552,344`) against a **degree- and weight-matched Shuffled Connectome** (`graph_core_shuffled.pt`, permuted target indices and edge weights, preserving `N`, `E`, out-degree distribution, and all 8 neuromorphic skills) across `n=25` matched patient trials (`PT_01..PT_05`, seeds `42..46`) in the **5 refractory subtypes where Glucose 4.0 + Safety (`3b`) failed 0/25 (`UNSAT_EXHAUSTED`)**:
- `SOLVED_HCC_Atezolizumab_Bevacizumab_Sensitive`
- `UNRESOLVED_HCC_CTNNB1_Beta_Catenin_Mutant_Immune_Exclusion`
- `SOLVED_CHOL_FGFR2_Fusion_Pemigatinib_Sensitive`
- `UNRESOLVED_CHOL_KRAS_TP53_CoMutated_Refractory`
- `UNRESOLVED_Medulloblastoma_Group3_MYC_Amplified`

**Observed Results (`shuffled_connectome_results.csv`):**
| Cohort (`n`) | Real Drosophila (`4B`) Solve Rate | Shuffled Connectome Solve Rate | Real Avg Steps | Shuffled Avg Steps | Step Overhead When Shuffled |
| :--- | :---: | :---: | :---: | :---: | :---: |
| All 5 Subtypes (`n=25`) | `25/25` (`100.0%`) | `25/25` (`100.0%`) | **`5,076`** | `6,012` | **`+18.4%`** (`936` extra steps) |
| `Medulloblastoma_MYC` (`n=5`) | `5/5` (`100.0%`) | `5/5` (`100.0%`) | **`22,980`** | `29,268` | **`+27.4%`** (`6,288` extra steps) |

**Scientific Interpretation:**
1. Maintaining the sparse 23,214-neuron reservoir architecture and all 8 closed-loop neuromorphic skills (`GABA`, `Octopamine`, `Dynamic Clause Weights`, `Blocking Clauses`, `Food Patch`, `Saccades`, `Synergies`, `Sensory Diffusion`) achieves `100%` solve rate even under randomized wiring (`0.0%` normal toxicity).
2. However, **biological Drosophila connectome wiring reduces search steps by `15.6%` overall (`5,076` vs `6,012`) and `21.5%` on the hardest `Medulloblastoma Group 3 MYC` subtype (`22,980` vs `29,268`)** relative to a degree-matched shuffled graph. *(Note: wall-clock `avg_dt` was `44.5s` for Real during shared 4-process GPU execution vs `31.5s` for Shuffled running solo; hardware-independent step count is the fair metric.)*

---

## 2. Hyperparameter Sensitivity Sweep (Response to Reviewer 1 #2)

**Design:** Swept `7` hyperparameter configurations (`100,000` max steps, `5,000` trajectories, `10%` noise, `seed=42`) across the `3` hardest refractory subtypes (`UNRESOLVED_NSCLC_EGFR_T790M_C797S_Resistant`, `UNRESOLVED_CML_Blast_Crisis_T315I_Ponatinib_Resistant`, `UNRESOLVED_Medulloblastoma_Group3_MYC_Amplified`; **`n=21` runs**).

**Observed Results (`hyperparam_sweep_results.csv`):**
| Configuration | Parameters | `NSCLC_T790M` | `CML_T315I` | `Medullo_MYC` | Solve Rate |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `baseline_default` | `gaba=0.6, decay=0.998, w_int=300, esc=20k` | `BCL2+EGFR` (`23,340st`, `96.32%`) | `AKT+RAF+STAT5` (`52,200st`, `99.94%`) | `AKT+ERK+MEK` (`20,820st`, `99.98%`) | `3/3` |
| `gaba_low_0.3` | `gaba=0.3, decay=0.995` | `BCL2+EGFR` (`120st`, `96.08%`) | `AKT+RAF+STAT5` (`57,570st`, `99.98%`) | `AKT+BCL2+MEK` (`24,960st`, `99.96%`) | `3/3` |
| `gaba_high_1.0` | `gaba=1.0, decay=0.999` | `BCL2+EGFR` (`17,580st`, `96.82%`) | `AKT+ERK+STAT5` (`43,920st`, `100.0%`) | `AKT+CDK4+ERK` (`28,800st`, `100.0%`) | `3/3` |
| `weight_fast_150` | `w_int=150` | `BCL2+EGFR` (`18,810st`, `96.04%`) | `MEK+PI3K+STAT5` (`36,750st`, `99.92%`) | `AKT+EGFR+MEK` (`23,400st`, `100.0%`) | `3/3` |
| `weight_slow_600` | `w_int=600` | `BCL2+EGFR` (`35,910st`, `96.02%`) | `AKT+MEK+STAT5` (`24,270st`, `99.94%`) | `AKT+ERK+MEK` (`21,210st`, `99.98%`) | `3/3` |
| `esc_early_10k` | `esc=10,000` | `BCL2+EGFR+mTOR` (`20,610st`, `96.06%`) | `AKT+RAF+STAT5` (`33,660st`, `99.96%`) | `AKT+ERK` (`18,330st`, `100.0%`) | `3/3` |
| `esc_late_30k` | `esc=30,000` | `BCL2+EGFR` (`27,990st`, `96.3%`) | `BCR_ABL1+PI3K+STAT5` (`57,480st`, `99.72%`) | `CDK4+EGFR+MET` (`30,870st`, `99.1%`) | `3/3` |

**Key Takeaways:**
- **`21 / 21` (`100.0%`) `biomedical_verified`**, **`0.0%` normal toxicity**, **`96.02%–100.0%` noisy apoptosis**.
- **Regimen stability:** In `NSCLC_T790M`, `6/7` configurations converged to the identical `BCL2 + EGFR` core (`esc_early_10k` added `mTOR`); in `CML_T315I`, `6/7` converged on `STAT5`-centered triplets (`STAT5` + `AKT/MEK/PI3K/RAF`).

---

## 3. External Literature & Clinical Trial Concordance (Response to Reviewer 1 #1)

Cross-validation of top `4B` discoveries in `UNRESOLVED` refractory subtypes against published preclinical and clinical literature:

| Subtype (`4B` Top Discovery) | External Literature & Trial Concordance |
| :--- | :--- |
| **`NSCLC_EGFR_T790M_C797S`** (`BCL2 + EGFR`, `19/25`) | Preclinical apoptotic-priming studies and Phase Ib trials (e.g., **ETCTN 9903** osimertinib + navitoclax; pelcitoclax + osimertinib) validate co-targeting `EGFR` + `BCL-2/BCL-xL` to eradicate persister/resistant EGFR-mutant NSCLC clones. |
| **`CML_Blast_T315I`** (`AKT+BCR_ABL1+JAK2`, `MEK+PI3K+STAT5`, `AKT+RAF+STAT5`) | Preclinical T315I blast-crisis models establish `JAK2/STAT5` (e.g., ponatinib + ruxolitinib) and `PI3K/AKT/MEK` bypass activation as the primary escape routes driving TKI resistance, supporting multi-node `JAK2/STAT5` + `PI3K/AKT/MEK` blockade. |
| **`DIPG_H3K27M`** (`AKT + PDGFR`, `BCL2 + PDGFR`) | *PDGFRA* amplification/mutation and `PI3K/AKT` hyperactivation (targeted by ONC201 and PDGFR/mTOR combinations such as dasatinib + everolimus) and `BCL2` inhibition (venetoclax combinations) are actively investigated in H3K27M DMG preclinical/Phase 1b frameworks. |
| **`PDAC_KRAS_G12D` & `CRC_MSS_KRAS_G12V`** (`KRAS + MEK`, `ERK + KRAS`) | Vertical `KRAS + MEK/ERK` blockade is well-established preclinically for deep p-ERK suppression against adaptive feedback reactivation in `KRAS`-mutant PDAC and CRC, with clinical development focused on managing overlapping MAPK tissue toxicities. |
| **`Medulloblastoma_Group3_MYC`** (`AKT + MEK + PI3K`, `AKT + BCL2 + ERK`) | Preclinical Group 3 *MYC*-amplified studies demonstrate synergistic suppression of sphere formation and survival via `PI3K/AKT` (e.g., BYL719, AZD5363) and `BH3`-mimetic `BCL2` inhibition paired with pathway/epigenetic co-targeting. |

**Proposed Priority Wet-Lab Validation Panel (for Reviewer 1 #1):**
1. **Osimertinib-resistant `EGFR T790M/C797S` NSCLC (`H1975` / engineered `C797S` lines):** Osimertinib + Venetoclax/Navitoclax (`BCL2 + EGFR`) via 72h CellTiter-Glo + Bliss synergy matrix + healthy human PBMC / bronchial epithelial counter-screen.
2. **Ponatinib-resistant `T315I` CML Blast Crisis (`Ba/F3-BCR-ABL-T315I` / `K562-R`):** Ponatinib/Ruxolitinib + AKT/MEK inhibitor (`AKT + BCR_ABL1 + JAK2` / `AKT + RAF + STAT5`) vs normal CD34+ bone marrow progenitor viability.
3. **Pediatric `H3K27M` DIPG (`SU-DIPG-IV/XIII`):** Avapritinib/Dasatinib + Capivasertib/Venetoclax (`AKT + PDGFR` / `BCL2 + PDGFR`) vs normal human astrocytes.
