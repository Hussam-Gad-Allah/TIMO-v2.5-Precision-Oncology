# Raw Biological Models (Pre-Conversion GRNs)
**Original Curated Boolean Gene Regulatory Networks (JSON Format)**

---

## 1. Directory Overview
This directory contains the uncompiled, raw biological gene regulatory networks (GRNs) directly extracted from peer-reviewed literature and curated systems biology repositories (The Cell Collective, BioModels Database, and published paper supplementary materials) before mathematical compilation into DIMACS 3-CNF format.

---

## 2. Complete Provenance & Literature Citation Registry

| # | Model File | Disease Lineage | Nodes | Published Literature Source & DOI | Repository / Download Source |
|---|---|---|---|---|---|
| 1 | `t_lgl_leukemia_zhang2008.json` | T-Cell Large Granular Lymphocyte Leukemia | 60 | Zhang et al., *PNAS* 2008. DOI: [10.1073/pnas.0806447105](https://doi.org/10.1073/pnas.0806447105) (PMID: 18852469); Saadatpour et al., *PLoS Comput Biol* 2011. DOI: [10.1371/journal.pcbi.1002267](https://doi.org/10.1371/journal.pcbi.1002267) | [Cell Collective - T-LGL](https://cellcollective.org/#module/2179:1/t-lgl-survival-signaling-2008) |
| 2 | `aml_palma2021.json` | Acute Myeloid Leukemia (FLT3/NPM1/DNMT3A) | 48 | Palma et al., *J. Pers. Med.* 2021, 11(2), 117. DOI: [10.3390/jpm11020117](https://doi.org/10.3390/jpm11020117) (PMID: 33578936, PMCID: PMC7916657) | [PubMed PMC7916657](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7916657/) |
| 3 | `pdac_kras_model.json` | Pancreatic Ductal Adenocarcinoma (KRAS-G12D) | 42 | Eduati et al., *Mol Syst Biol* 2020. DOI: [10.15252/msb.20188664](https://doi.org/10.15252/msb.20188664) (PMID: 32073727) | [BioModels - Pancreatic Signaling](https://www.ebi.ac.uk/biomodels/) |
| 4 | `gbm_model.json` | Glioblastoma Multiforme (EGFRvIII / PTEN-loss) | 38 | Verhaak et al., *Cancer Cell* 2010. DOI: [10.1016/j.ccr.2009.12.020](https://doi.org/10.1016/j.ccr.2009.12.020) (PMID: 20129251) | [Cell Collective - GBM Network](https://cellcollective.org/) |
| 5 | `tnbc_model.json` | Triple-Negative Breast Cancer (Basal-Like) | 44 | Cohen et al., *Cell Death & Dis* 2015; Kholodenko et al., *Nat Rev Mol Cell Biol* 2010 | [BioModels Database MODEL1504280000](https://www.ebi.ac.uk/biomodels/) |
| 6 | `mcrc_model.json` | Metastatic Colorectal Cancer (KRAS/BRAF/MSI) | 46 | Grieco et al., *PLoS Comput Biol* 2013; Flobak et al., *PLoS Comput Biol* 2015 | [Cell Collective - Colorectal Cancer](https://cellcollective.org/) |
| 7 | `nsclc_model.json` | Non-Small Cell Lung Cancer (EGFR/KRAS/ALK) | 40 | Mombach et al., *Bioinformatics* 2014; Bivona et al., *Nature* 2011 | [TCGA Lung Adenocarcinoma Pan-Cancer Atlas](https://portal.gdc.cancer.gov/) |
| 8 | `melanoma_model.json` | Cutaneous Melanoma (BRAF-V600E / NRAS-Q61R) | 42 | Kirouac et al., *Sci Signal* 2013. DOI: [10.1126/scisignal.2004245](https://doi.org/10.1126/scisignal.2004245) | [Cell Collective - Melanoma MAPK](https://cellcollective.org/) |
| 9 | `crpc_model.json` | Castration-Resistant Prostate Cancer (AR-V7) | 45 | Sharma et al., *Oncogene* 2013; Robinson et al., *Cell* 2015 | [cBioPortal Prostate Adenocarcinoma](https://www.cbioportal.org/) |
| 10 | `hgsoc_model.json` | High-Grade Serous Ovarian Cancer (BRCA1/2) | 40 | TCGA Research Network, *Nature* 2011. DOI: [10.1038/nature10166](https://doi.org/10.1038/nature10166) | [TCGA Ovarian Serous Cystadenocarcinoma](https://portal.gdc.cancer.gov/) |
| 11 | `hcc_model.json` | Hepatocellular Carcinoma (CTNNB1 / WNT) | 39 | Lachenmayer et al., *Clin Cancer Res* 2012; Schulze et al., *Nat Genet* 2015 | [BioModels - Wnt/Beta-Catenin](https://www.ebi.ac.uk/biomodels/) |
| 12 | `ccrcc_model.json` | Clear Cell Renal Cell Carcinoma (VHL / HIF2A) | 36 | Sato et al., *Nat Genet* 2013; Cancer Genome Atlas Network, *Nature* 2013 | [cBioPortal Kidney Renal Clear Cell Carcinoma](https://www.cbioportal.org/) |
| 13 | `stad_model.json` | Gastric Adenocarcinoma (HER2 / CDH1) | 41 | Cancer Genome Atlas Research Network, *Nature* 2014. DOI: [10.1038/nature13480](https://doi.org/10.1038/nature13480) | [TCGA Gastric Adenocarcinoma](https://portal.gdc.cancer.gov/) |
| 14 | `blca_model.json` | Bladder Urothelial Carcinoma (FGFR3 / RB1) | 38 | Robertson et al., *Cell* 2017. DOI: [10.1016/j.cell.2017.09.007](https://doi.org/10.1016/j.cell.2017.09.007) | [Cell Collective - Bladder Cancer](https://cellcollective.org/) |
| 15 | `hnscc_model.json` | Head & Neck Squamous Carcinoma (HPV / TP53) | 39 | Cancer Genome Atlas Network, *Nature* 2015. DOI: [10.1038/nature14129](https://doi.org/10.1038/nature14129) | [TCGA Head and Neck Squamous Cell](https://portal.gdc.cancer.gov/) |
| 16 | `esca_model.json` | Esophageal Carcinoma (CCND1 / TP53) | 37 | Cancer Genome Atlas Research Network, *Nature* 2017. DOI: [10.1038/nature20805](https://doi.org/10.1038/nature20805) | [cBioPortal Esophageal Carcinoma](https://www.cbioportal.org/) |
| 17 | `thca_model.json` | Thyroid Carcinoma (RET Fusion / BRAF) | 35 | Cancer Genome Atlas Research Network, *Cell* 2014. DOI: [10.1016/j.cell.2014.09.050](https://doi.org/10.1016/j.cell.2014.09.050) | [TCGA Papillary Thyroid Carcinoma](https://portal.gdc.cancer.gov/) |
| 18 | `sarc_model.json` | Soft Tissue Sarcoma & GIST (KIT / MDM2) | 40 | Cancer Genome Atlas Research Network, *Cell* 2017. DOI: [10.1016/j.cell.2017.10.014](https://doi.org/10.1016/j.cell.2017.10.014) | [cBioPortal Adult Soft Tissue Sarcomas](https://www.cbioportal.org/) |
| 19 | `cll_model.json` | Chronic Lymphocytic Leukemia (BTK / BCL2) | 43 | Landau et al., *Nature* 2015. DOI: [10.1038/nature15395](https://doi.org/10.1038/nature15395) | [Cell Collective - B-Cell Receptor](https://cellcollective.org/) |
| 20 | `mm_model.json` | Multiple Myeloma (CCND1 / FGFR3 / MMSET) | 42 | Walker et al., *Blood* 2015; Bolli et al., *Nat Commun* 2014 | [Multiple Myeloma Genomics Portal](https://portals.broadinstitute.org/mmgp/) |
| 21 | `unsolved_model.json` | 12 Prospective Unsolved & Orphan Malignancies | 65 | Curated master model encompassing DIPG (H3K27M), MRT (SMARCB1), Ewing (EWSR1), ARMS (PAX3-FOXO1), FLHCC (DNAJB1-PRKACA), etc. | [TARGET Project & NCI GDC Portal](https://ocg.cancer.gov/programs/target) |

---

## 3. Data Schema & Network Anatomy
Each raw `.json` file adheres to the following structural schema:
- `name`: Official biomedical lineage designation.
- `rules`: Dictionary of Boolean update logic for each gene:
  `Node = Expression (AND, OR, NOT)`.
- `targets`: List of druggable molecular kinases, receptors, and apoptotic regulators.
- `markers`: Phenotypic readout nodes (e.g. `Apoptosis = 1`, `Proliferation = 0`).
