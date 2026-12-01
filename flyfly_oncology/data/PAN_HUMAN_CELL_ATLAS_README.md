# Pan-Human Whole-Body Cellular Safety Atlas
**Official Reference & Documentation Registry for 10 Human Physiological Organ Systems**  
**Computational Oncology Framework:** TIMO v2 Precision Oncology Engine  
**Release Version:** 2.0.0-Clinical-PanHuman  
**Date of Compilation:** 2026-11-22  

---

## 1. Directory & Atlas Overview
This directory houses the Pan-Human Whole-Body Cellular Safety Atlas (`pan_human_cell_atlas.json`), an integrated in silico toxicological knowledge base designed to evaluate systemic, multi-organ safety for AI-discovered oncology regimens. Rather than evaluating a single cell lineage in isolation, this atlas evaluates candidate drugs across all 10 physiological organ systems encompassing 54 normal tissue sites (GTEx v8) and over 82 distinct human cell lineages (Human Protein Atlas v23).

---

## 2. Physiological Organ Systems Classification

| # | Organ System Designation | Covered Anatomical Tissues (GTEx / HPA) | Critical Differentiating Cell Types | Dose-Limiting Human Toxicity Monitored |
| :---: | :--- | :--- | :--- | :--- |
| **01** | `1_Cardiovascular` | Heart (Left Ventricle, Atrial Appendage), Aorta, Coronary Artery | Cardiomyocytes, Endothelial Cells, Vascular Smooth Muscle | Heart Failure, Troponin Leakage, Arrhythmia, QT Prolongation |
| **02** | `2_Hematopoietic_Lymphoid` | Bone Marrow, Peripheral Blood, Spleen, Lymph Nodes | Megakaryocytes, Platelets, Erythroblasts, Neutrophils, HSCs | Thrombocytopenia, Severe Anemia, Neutropenia, Pancytopenia |
| **03** | `3_Central_Peripheral_Nervous` | Cerebral Cortex, Cerebellum, Spinal Cord, Sciatic Nerve | Pyramidal Neurons, Astrocytes, Microglia, Schwann Cells | Peripheral Sensory Neuropathy, Encephalopathy, Seizures |
| **04** | `4_Renal_Urinary` | Kidney (Cortex, Medulla), Urinary Bladder | Podocytes, Proximal Tubule Epithelium, Glomerular Cells | Acute Kidney Injury (AKI), Tubular Necrosis, Proteinuria |
| **05** | `5_Hepatic_Biliary` | Liver, Gallbladder, Bile Ducts | Hepatocytes, Kupffer Cells, Hepatic Stellate Cells | Drug-Induced Liver Injury (DILI), Transaminitis, Jaundice |
| **06** | `6_Pulmonary_Respiratory` | Lung, Bronchus, Trachea | Alveolar Type I & II Pneumocytes, Ciliated Epithelial Cells | Interstitial Lung Disease (ILD), Pulmonary Fibrosis, Hypoxia |
| **07** | `7_Gastrointestinal_Digestive` | Stomach, Small Intestine, Colon, Esophagus | Enterocytes, Goblet Cells, Parietal Cells, Paneth Cells | Severe Mucositis, Enteropathy, Toxic Colitis, Diarrhea |
| **08** | `8_Endocrine_Metabolic` | Pancreas (Endocrine Islets), Thyroid, Adrenal Gland, Pituitary | Pancreatic Beta/Alpha Islets, Thyroid Follicular Cells | Insulin-Resistant Hyperglycemia, Thyroiditis, Adrenal Crisis |
| **09** | `9_Musculoskeletal_Connective` | Skeletal Muscle, Articular Cartilage, Bone Cortex | Skeletal Myocytes, Chondrocytes, Osteoblasts, Osteoclasts | Rhabdomyolysis, Myalgia, CPK Elevation, Osteonecrosis |
| **10** | `10_Integumentary_Barrier` | Epidermis, Dermis, Hair Follicles, Sebaceous Glands | Basal Keratinocytes, Melanocytes, Follicular Stem Cells | Severe Papulopustular Rash, Stevens-Johnson Syndrome, Alopecia |

---

## 3. Authoritative International Data Sources & Citations

1. **The Human Protein Atlas (HPA v23)**
   - *Scope:* Proteomic and single-cell RNA sequencing profiling across all major human organs and tissues.
   - *Citation:* Uhlén et al., "Tissue-based map of the human proteome", *Science*, 2015, 347(6220): 1260419.
   - *DOI:* [10.1126/science.1260419](https://doi.org/10.1126/science.1260419) | *PMID:* 25613900
   - *Portal:* [https://www.proteinatlas.org](https://www.proteinatlas.org)

2. **The Genotype-Tissue Expression (GTEx) Consortium (v8 Release)**
   - *Scope:* Comprehensive transcriptomic atlas of 54 non-diseased human tissue sites from 948 post-mortem donors.
   - *Citation:* GTEx Consortium, "The GTEx Consortium atlas of genetic regulatory effects across human tissues", *Science*, 2020, 369(6509): 1318-1330.
   - *DOI:* [10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776) | *PMID:* 32913098
   - *Portal:* [https://gtexportal.org](https://gtexportal.org)

3. **Broad Institute Cancer Dependency Map (DepMap Project Achilles 23Q4)**
   - *Scope:* Systematic genome-scale CRISPR-Cas9 drop-out screens cataloging Pan-Essential vs Lineage-Selective genes.
   - *Citation:* Tsherniak et al., "Defining a Cancer Dependency Map", *Cell*, 2017, 170(3): 564-576.
   - *DOI:* [10.1016/j.cell.2017.07.005](https://doi.org/10.1016/j.cell.2017.07.005) | *PMID:* 28753430
   - *Portal:* [https://depmap.org](https://depmap.org)

4. **FDA SIDER Adverse Drug Events & Clinical Safety Repository**
   - *Scope:* Clinical drug labelings, adverse drug reactions, and frequency mappings across human organ systems.
   - *Citation:* Kuhn et al., "The SIDER database of drugs and side effects", *Nucleic Acids Res*, 2016, 44(D1): D1075-D1079.
   - *DOI:* [10.1093/nar/gkv1075](https://doi.org/10.1093/nar/gkv1075) | *PMID:* 26481356
   - *Portal:* [http://sideeffects.embl.de](http://sideeffects.embl.de)

5. **Tabula Sapiens Consortium**
   - *Scope:* A multiple-organ, single-cell transcriptomic atlas of humans.
   - *Citation:* Tabula Sapiens Consortium, "The Tabula Sapiens: A multiple-organ, single-cell transcriptomic atlas of humans", *Science*, 2022, 376(6594): eabl4896.
   - *DOI:* [10.1126/science.abl4896](https://doi.org/10.1126/science.abl4896) | *PMID:* 35549404

---

## 4. Algorithmic Integration with the Fly SNN Solver
* When the Spiking Neural Network (SNN) connectome proposes candidate drug targets, the solver passes the active target vector to `PanHumanCellAtlas.evaluate_regimen_safety()`.
* If any organ hazard exceeds the permissible physiological limit ($\theta = 0.30$):
  1. The candidate is flagged as `is_toxic = True`.
  2. A **SAT No-Good Blocking Clause** is compiled into memory: $\bigvee_{d \in \mathcal{D}} \neg \text{DRUG}(d)$.
  3. A **GABAergic Hyperpolarization Spike** ($+8.0$ to $+14.0$ concentration) is injected into the motor cluster of those genes in the Fly brain connectome, instantly repelling the search trajectory away from the toxic organ-damaging space.
