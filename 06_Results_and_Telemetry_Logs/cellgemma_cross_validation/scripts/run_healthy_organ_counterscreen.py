import json
import math
import pathlib
import re
import sys
import time

import numpy as np
import pandas as pd
import safetensors.torch
import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

import os
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import space_engine

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
CG_ROOT = SCRIPT_DIR.parent
REPO_ROOT = CG_ROOT.parents[1]
ROOT = CG_ROOT / "outputs"
RAW_DIR = CG_ROOT / "raw_logs"
MODEL_DIR = pathlib.Path(os.environ.get("CELLGEMMA_MODEL_DIR", str(REPO_ROOT / "models" / "cellgemma-e4b")))
HPA_TSV = pathlib.Path(os.environ.get("HPA_TISSUE_TSV", str(CG_ROOT / "hpa_normal_tissues" / "rna_tissue_consensus.tsv")))
SMILES_PATH = RAW_DIR / "drug_smiles_verified.json"
STAGE1_CACHE = RAW_DIR / "cellgemma_tumor_perturbations_cache.json"
HEALTHY_CACHE = RAW_DIR / "cellgemma_healthy_organ_cache.json"
MATRIX_CSV = REPO_ROOT / "06_Results_and_Telemetry_Logs" / "master_batch_runs" / "pan_cancer_8track_master_matrix.csv"
FINAL_PATIENT_CSV = ROOT / "timo_1475_cellgemma_full_validation.csv"
FINAL_SUBTYPE_CSV = ROOT / "timo_59_subtype_cellgemma_full_summary.csv"
FINAL_REPORT_MD = ROOT / "CELLGEMMA_TIMO_1475_VALIDATION_REPORT.md"

ORGAN_MAP = {
    "01_Lung_Cancer_NSCLC": "lung",
    "02_Small_Cell_Lung_Cancer_SCLC": "lung",
    "03_Pancreatic_Ductal_Adenocarcinoma_PDAC": "pancreas",
    "04_Colorectal_Adenocarcinoma_CRC": "colon",
    "05_Gastric_Stomach_Adenocarcinoma_STAD": "stomach",
    "06_Esophageal_Carcinoma_ESCA": "esophagus",
    "07_Hepatocellular_Carcinoma_HCC": "liver",
    "08_Cholangiocarcinoma_CHOL": "gallbladder",
    "09_Glioblastoma_Multiforme_GBM": "cerebral cortex",
    "10_Diffuse_Intrinsic_Pontine_Glioma_DIPG": "cerebral cortex",
    "11_Low_Grade_Glioma_LGG": "cerebral cortex",
    "12_Pediatric_Medulloblastoma_MB": "cerebellum",
    "13_Pediatric_Neuroblastoma_NB": "adrenal gland",
    "14_Acute_Promyelocytic_Leukemia_APL": "bone marrow",
    "15_Acute_Myeloid_Leukemia_AML": "bone marrow",
    "16_Chronic_Myeloid_Leukemia_CML": "bone marrow",
    "17_Chronic_Lymphocytic_Leukemia_CLL": "lymph node",
    "18_Acute_Lymphoblastic_Leukemia_ALL": "bone marrow",
    "19_Multiple_Myeloma_MM": "bone marrow",
    "20_Diffuse_Large_B_Cell_Lymphoma_DLBCL": "lymph node",
    "21_Cutaneous_Melanoma_SKCM": "skin",
    "22_Breast_Carcinoma_BRCA": "breast",
    "23_Castration_Resistant_Prostate_Cancer_CRPC": "prostate",
    "24_Clear_Cell_Renal_Cell_Carcinoma_ccRCC": "kidney",
    "25_Bladder_Urothelial_Carcinoma_BLCA": "urinary bladder",
    "26_High_Grade_Serous_Ovarian_Cancer_HGSOC": "ovary",
    "27_Endometrial_Uterine_Carcinoma_UCEC": "endometrium",
    "28_Cervical_Squamous_Cell_Carcinoma_CESC": "cervix",
    "29_Head_and_Neck_Squamous_Cell_Carcinoma_HNSCC": "tongue",
    "30_Thyroid_Carcinoma_THCA": "thyroid gland",
    "31_Soft_Tissue_and_Bone_Sarcoma_SARC": "smooth muscle",
    "32_Malignant_Pleural_Mesothelioma_MPM": "lung",
}

VITAL_SENTINEL_ORGANS = ["heart muscle", "liver", "kidney", "bone marrow", "cerebral cortex"]
CORE_SENTINEL_DRUGS = [
    "Venetoclax", "Osimertinib", "Capivasertib", "Alpelisib", "Trametinib",
    "Everolimus", "Ulixertinib", "Embelin", "Birinapant", "Imatinib",
    "Gilteritinib", "Dasatinib", "Dabrafenib", "Selpercatinib", "Belzutifan",
    "Olaparib", "Palbociclib", "Tretinoin", "Bortezomib", "Vorinostat",
]

HEALTHY_TOX_MARKERS = {
    "apoptosis_er_stress_up": {
        "BAX", "BAK1", "BBC3", "PMAIP1", "BID", "BIK", "BNIP3", "CASP3", "CASP8",
        "ATF4", "DDIT3", "CDKN1A", "GADD45A", "PPP1R15A", "HMOX1", "TNFAIP3", "NFKBIA",
    },
    "mito_oxphos_loss_dn": {
        "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-ATP8", "MT-CYB",
        "MT-ND1", "MT-ND2", "MT-ND4", "MT-ND5", "MT-ND6", "VDAC1",
    },
    "essential_survival_loss_dn": {
        "BCL2", "MCL1", "BCL2L1", "ACTB", "GAPDH", "EEF2", "EEF1A1", "HSP90AB1", "HSPA8",
    },
}


def build_hpa_baselines(hpa_df: pd.DataFrame, genes_rpe1: list[str], genes_parse: list[str]) -> dict:
    # Map tissue -> {GENE: nTPM}
    tissues = sorted(set(ORGAN_MAP.values()) | set(VITAL_SENTINEL_ORGANS))
    sub = hpa_df[hpa_df["Tissue"].isin(tissues)].copy()
    sub["GENE"] = sub["Gene name"].astype(str).str.upper()
    baselines = {}
    for tis in tissues:
        tdf = sub[sub["Tissue"] == tis]
        ntpm_map = dict(zip(tdf["GENE"], tdf["nTPM"].astype(float)))
        dec_name = "parse" if tis in ("bone marrow", "lymph node") else "rpe1"
        g_list = genes_parse if dec_name == "parse" else genes_rpe1
        raw_log = np.array([math.log1p(max(0.0, ntpm_map.get(g, 0.0))) for g in g_list], dtype=np.float32)
        nz = raw_log[raw_log > 0.2]
        med = float(np.median(nz)) if len(nz) else 1.0
        # Match CellGemma positive expression median (~0.443 for 18k-gene decoders)
        ctrl_vec = (raw_log * (0.443 / max(med, 1e-6))).astype(np.float32)
        baselines[tis] = {"decoder_key": dec_name, "ctrl_expr": ctrl_vec}
    return baselines


def decode_healthy_lfc(decoder, mean_deltas: dict[str, float], genes: list[str], g2i: dict[str, int], ctrl_expr: np.ndarray, baseline: np.ndarray, raw_text: str) -> dict:
    up, down, interleaved = [], [], []
    seen = set()
    for tok in raw_text.split():
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            continue
        sym = tok[1:].upper()
        if sym in g2i and sym not in seen:
            seen.add(sym)
            if tok[0] == "+":
                up.append(sym)
                interleaved.append(("+" + sym, sym, len(up)))
            else:
                down.append(sym)
                interleaved.append(("-" + sym, sym, len(down)))

    residual_vec = np.zeros_like(baseline)
    if up or down:
        task_oh = [0.0] * 7 + [1.0]
        eff_up, eff_dn = float(len(up)), float(len(down))
        feats, ctrl_vals, idxs = [], [], []
        for is_up, gl in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(gl):
                idx = g2i[g]
                feats.append([is_up, float(rank), eff_up, eff_dn] + task_oh)
                ctrl_vals.append(float(baseline[idx]))
                idxs.append(idx)
        with torch.no_grad():
            deltas = decoder(
                torch.tensor(feats, dtype=torch.float32),
                torch.tensor(ctrl_vals, dtype=torch.float32),
            )
        residual_vec[idxs] = deltas.cpu().numpy().flatten()

    pred_expr = baseline + residual_vec
    lfc = pred_expr - ctrl_expr
    lfc_map = {}
    for _, g, _ in interleaved:
        idx = g2i[g]
        lfc_map[g] = round(float(lfc[idx]), 4)

    apop_up = sum(v for g, v in lfc_map.items() if g in HEALTHY_TOX_MARKERS["apoptosis_er_stress_up"] and v > 0)
    mito_dn = sum(-v for g, v in lfc_map.items() if g in HEALTHY_TOX_MARKERS["mito_oxphos_loss_dn"] and v < 0)
    surv_dn = sum(-v for g, v in lfc_map.items() if g in HEALTHY_TOX_MARKERS["essential_survival_loss_dn"] and v < 0)
    tox_score = round(float(apop_up + mito_dn + surv_dn), 4)
    flagged_genes = sorted(
        [
            f"+{g}({lfc_map[g]:+.2f})" for g in lfc_map if g in HEALTHY_TOX_MARKERS["apoptosis_er_stress_up"] and lfc_map[g] > 0.10
        ] + [
            f"-{g}({lfc_map[g]:+.2f})" for g in lfc_map if (g in HEALTHY_TOX_MARKERS["mito_oxphos_loss_dn"] or g in HEALTHY_TOX_MARKERS["essential_survival_loss_dn"]) and lfc_map[g] < -0.10
        ]
    )
    return {
        "count_up": len(up),
        "count_down": len(down),
        "healthy_tox_score": tox_score,
        "apop_stress_up": round(float(apop_up), 4),
        "mito_loss_dn": round(float(mito_dn), 4),
        "essential_loss_dn": round(float(surv_dn), 4),
        "flagged_genes": flagged_genes,
    }


def parse_row_drugs(raw_str: str, smiles_db: dict) -> list[str]:
    from run_timo_1475_cellgemma import DRUG_TOKEN_MAP
    out = []
    for part in str(raw_str).split(" + "):
        part = part.strip()
        clean = re.sub(r"\s*\[[^\]]+\]", "", part)
        clean = re.sub(r"\s*\([^)]+\)", "", clean).strip()
        mapped = DRUG_TOKEN_MAP.get(clean)
        if mapped is None:
            mapped = [k for k in smiles_db if k.lower() in part.lower()]
        for d in mapped:
            if d in smiles_db and d not in out:
                out.append(d)
    return out


def main():
    smiles_db = json.loads(SMILES_PATH.read_text(encoding="utf-8"))
    hpa_df = pd.read_csv(HPA_TSV, sep="\t")
    df = pd.read_csv(MATRIX_CSV)
    b4 = df[df["track_id"].astype(str) == "4b"].copy()

    # Load rpe1 and parse decoders from local NVMe
    decoders = {}
    mean_deltas_by_dec = {}
    genes_by_dec = {}
    g2i_by_dec = {}
    for dec_name in ("rpe1", "parse"):
        cfg = json.loads((MODEL_DIR / f"decoders/{dec_name}/config.json").read_text(encoding="utf-8"))
        dec = space_engine.ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
        dec.load_state_dict(safetensors.torch.load_file(str(MODEL_DIR / f"decoders/{dec_name}/model.safetensors")))
        dec.eval()
        raw_d = json.loads((MODEL_DIR / f"decoders/{dec_name}/mean_delta_global.json").read_text(encoding="utf-8"))
        md = {k.upper(): float(v) for k, v in raw_d.items()}
        g_list = list(md.keys())
        decoders[dec_name] = dec
        mean_deltas_by_dec[dec_name] = md
        genes_by_dec[dec_name] = g_list
        g2i_by_dec[dec_name] = {g: i for i, g in enumerate(g_list)}

    hpa_baselines = build_hpa_baselines(hpa_df, genes_by_dec["rpe1"], genes_by_dec["parse"])

    # Collect all unique (matched_healthy_tissue, drug) + vital organ sentinel pairs
    pairs = set()
    for _, row in b4.iterrows():
        tis = ORGAN_MAP[row["primary_cancer"]]
        for d in parse_row_drugs(row["clinical_drug_regimen"], smiles_db):
            pairs.add((tis, d))
    for v_org in VITAL_SENTINEL_ORGANS:
        for d in CORE_SENTINEL_DRUGS:
            if d in smiles_db:
                pairs.add((v_org, d))

    pairs_sorted = sorted(pairs)
    h_cache = json.loads(HEALTHY_CACHE.read_text(encoding="utf-8")) if HEALTHY_CACHE.exists() else {}
    todo = [(tis, d) for (tis, d) in pairs_sorted if f"{tis}::{d}" not in h_cache]
    print(f"Healthy Organ Counter-Screen: {len(pairs_sorted)} total (tissue, drug) pairs | {len(todo)} remaining", flush=True)

    if todo:
        t0 = time.perf_counter()
        tok = AutoTokenizer.from_pretrained(str(MODEL_DIR), local_files_only=True)
        tok.padding_side = "left"
        if tok.pad_token_id is None:
            tok.pad_token_id = tok.eos_token_id
        model = AutoModelForCausalLM.from_pretrained(
            str(MODEL_DIR), dtype=torch.bfloat16, low_cpu_mem_usage=True, local_files_only=True
        ).to("cuda")
        model.eval()
        eot_id = tok.convert_tokens_to_ids("<turn|>")
        print(f"Loaded CellGemma NVMe for Stage 2 in {time.perf_counter()-t0:.2f}s | VRAM={torch.cuda.memory_allocated()/(1024**3):.2f} GB", flush=True)

        # Precompute tissue source strings + baseline vectors
        tis_pre = {}
        for tis, info in hpa_baselines.items():
            dk = info["decoder_key"]
            g_list = genes_by_dec[dk]
            md = mean_deltas_by_dec[dk]
            ctrl_expr = info["ctrl_expr"]
            mean_vec = np.array([md.get(g, 0.0) for g in g_list], dtype=np.float32)
            baseline = np.maximum(0.0, ctrl_expr + mean_vec)
            src_str = " ".join([g_list[i] for i in np.argsort(ctrl_expr)[::-1] if ctrl_expr[i] > 0][:1000])
            mean_str = " ".join([g_list[i] for i in np.argsort(baseline)[::-1] if baseline[i] > 0][:1000])
            tis_pre[tis] = (dk, ctrl_expr, baseline, src_str, mean_str)

        BS = 6
        for start in range(0, len(todo), BS):
            batch = todo[start:start + BS]
            prompts = []
            for tis, dname in batch:
                _, _, _, src_str, mean_str = tis_pre[tis]
                sm = smiles_db[dname]["smiles"]
                p_txt = (
                    f"{space_engine.PREAMBLE}\n\n"
                    f"Drug name: {dname}\nDrug SMILES: {sm}\nConcentration: 0.5 uM\n\n"
                    f"Source: {src_str}\n\nMean Global prediction: {mean_str}\nTarget: "
                )
                prompts.append(f"<bos><|turn>user\n{p_txt}<turn|>\n<|turn>model\n")

            inputs = tok(prompts, return_tensors="pt", padding=True, add_special_tokens=False).to("cuda")
            t_b = time.perf_counter()
            with torch.inference_mode():
                out = model.generate(
                    **inputs,
                    max_new_tokens=192,
                    do_sample=False,
                    pad_token_id=tok.pad_token_id,
                    eos_token_id=[tok.eos_token_id, eot_id],
                )
            dt_b = time.perf_counter() - t_b
            in_len = inputs["input_ids"].shape[1]
            for bi, (tis, dname) in enumerate(batch):
                raw_text = tok.decode(out[bi, in_len:], skip_special_tokens=True).strip()
                dk, ctrl_expr, baseline, _, _ = tis_pre[tis]
                parsed = decode_healthy_lfc(
                    decoders[dk], mean_deltas_by_dec[dk], genes_by_dec[dk], g2i_by_dec[dk],
                    ctrl_expr, baseline, raw_text
                )
                parsed["tissue"] = tis
                parsed["drug"] = dname
                parsed["decoder"] = dk
                h_cache[f"{tis}::{dname}"] = parsed

            HEALTHY_CACHE.write_text(json.dumps(h_cache), encoding="utf-8")
            done_n = start + len(batch)
            sample_summary = ", ".join(f"{d}@{t[:6]}={h_cache[f'{t}::{d}']['healthy_tox_score']:.2f}" for t, d in batch[:3])
            print(f"[HEALTHY {done_n:3d}/{len(todo)}] batch={dt_b:.1f}s ({dt_b/len(batch):.2f}s/item) | {sample_summary}", flush=True)

    # Integrate Stage 1 (Tumor) + Stage 2 (Matched Healthy Tissue + Vital Organs) across all 1,475 patients
    s1_p = ROOT / "timo_1475_cellgemma_patient_validation.csv"
    s1_df = pd.read_csv(s1_p if s1_p.exists() else (ROOT / "timo_1475_cellgemma_full_validation.csv"))
    h_tox_matched, h_apop_matched, h_mito_matched, h_flags_matched = [], [], [], []
    h_heart_tox, h_liver_tox, h_kidney_tox, h_marrow_tox, h_brain_tox = [], [], [], [], []
    selectivity_idx = []
    selectivity_verdict = []

    for _, r in s1_df.iterrows():
        tis = ORGAN_MAP[r["primary_cancer"]]
        drgs = [x for x in str(r["cellgemma_drugs"]).split(";") if x and x != "nan"]

        def _agg(org_name):
            vals = [h_cache[f"{org_name}::{d}"] for d in drgs if f"{org_name}::{d}" in h_cache]
            if not vals:
                return np.nan, np.nan, np.nan, ""
            mx_tox = max(v["healthy_tox_score"] for v in vals)
            mn_tox = float(np.mean([v["healthy_tox_score"] for v in vals]))
            ap = float(np.mean([v["apop_stress_up"] for v in vals]))
            mt = float(np.mean([v["mito_loss_dn"] for v in vals]))
            fl = "; ".join(sorted({fg for v in vals for fg in v["flagged_genes"]})[:8])
            return round(mx_tox, 3), round(ap, 3), round(mt, 3), fl

        mt_tox, mt_ap, mt_mi, mt_fl = _agg(tis)
        h_tox_matched.append(mt_tox)
        h_apop_matched.append(mt_ap)
        h_mito_matched.append(mt_mi)
        h_flags_matched.append(mt_fl)

        h_heart_tox.append(_agg("heart muscle")[0])
        h_liver_tox.append(_agg("liver")[0])
        h_kidney_tox.append(_agg("kidney")[0])
        h_marrow_tox.append(_agg("bone marrow")[0])
        h_brain_tox.append(_agg("cerebral cortex")[0])

        t_press = float(r["drug_pressure"]) if pd.notna(r["drug_pressure"]) else float(r["crispr_pressure"])
        if pd.isna(mt_tox):
            selectivity_idx.append(np.nan)
            selectivity_verdict.append("NO_SMALL_MOLECULE")
        else:
            si = round(t_press - mt_tox, 3)
            selectivity_idx.append(si)
            if mt_tox <= 0.50 and t_press > 0.30:
                selectivity_verdict.append("HIGHLY_SELECTIVE_LOW_HEALTHY_STRESS")
            elif si > 0.25:
                selectivity_verdict.append("SELECTIVE_FAVORABLE_MARGIN")
            elif si >= -0.25:
                selectivity_verdict.append("BORDERLINE_SHARED_PATHWAY_STRESS")
            else:
                selectivity_verdict.append("CAUTION_ELEVATED_HEALTHY_OXPHOS_STRESS")

    s1_df["matched_healthy_tissue"] = s1_df["primary_cancer"].map(ORGAN_MAP)
    s1_df["matched_healthy_max_tox"] = h_tox_matched
    s1_df["matched_healthy_apop_up"] = h_apop_matched
    s1_df["matched_healthy_mito_dn"] = h_mito_matched
    s1_df["matched_healthy_flags"] = h_flags_matched
    s1_df["vital_heart_tox"] = h_heart_tox
    s1_df["vital_liver_tox"] = h_liver_tox
    s1_df["vital_kidney_tox"] = h_kidney_tox
    s1_df["vital_marrow_tox"] = h_marrow_tox
    s1_df["vital_brain_tox"] = h_brain_tox
    s1_df["tumor_minus_healthy_margin"] = selectivity_idx
    s1_df["cellgemma_safety_verdict"] = selectivity_verdict
    s1_df.to_csv(FINAL_PATIENT_CSV, index=False, encoding="utf-8")

    sub_rows = []
    for (pc, sub), grp in s1_df.groupby(["primary_cancer", "subtype_folder"]):
        sub_rows.append({
            "primary_cancer": pc,
            "subtype_folder": sub,
            "matched_healthy_tissue": grp["matched_healthy_tissue"].iloc[0],
            "n_patients": len(grp),
            "timo_kill_noisy": round(grp["timo_kill_noisy"].mean(), 2),
            "timo_normal_tox": round(grp["timo_normal_tox"].mean(), 2),
            "timo_immunity_pct": round(grp["timo_immunity_pct"].mean(), 2),
            "top_targets": grp["inhibited_genes"].mode().iloc[0],
            "top_drugs": grp["clinical_drug_regimen"].mode().iloc[0],
            "cg_crispr_pressure": round(grp["crispr_pressure"].mean(), 3),
            "cg_crispr_axes_5": round(grp["crispr_axes_5"].mean(), 2),
            "cg_drug_pressure": round(grp["drug_pressure"].dropna().mean(), 3) if grp["drug_pressure"].notna().any() else np.nan,
            "cg_healthy_max_tox": round(grp["matched_healthy_max_tox"].dropna().mean(), 3) if grp["matched_healthy_max_tox"].notna().any() else np.nan,
            "cg_heart_tox": round(grp["vital_heart_tox"].dropna().mean(), 3) if grp["vital_heart_tox"].notna().any() else np.nan,
            "cg_liver_tox": round(grp["vital_liver_tox"].dropna().mean(), 3) if grp["vital_liver_tox"].notna().any() else np.nan,
            "cg_kidney_tox": round(grp["vital_kidney_tox"].dropna().mean(), 3) if grp["vital_kidney_tox"].notna().any() else np.nan,
            "cg_marrow_tox": round(grp["vital_marrow_tox"].dropna().mean(), 3) if grp["vital_marrow_tox"].notna().any() else np.nan,
            "cg_brain_tox": round(grp["vital_brain_tox"].dropna().mean(), 3) if grp["vital_brain_tox"].notna().any() else np.nan,
            "cg_selectivity_margin": round(grp["tumor_minus_healthy_margin"].dropna().mean(), 3) if grp["tumor_minus_healthy_margin"].notna().any() else np.nan,
            "dominant_safety_verdict": grp["cellgemma_safety_verdict"].mode().iloc[0],
        })
    sub_df = pd.DataFrame(sub_rows).sort_values("cg_selectivity_margin", ascending=False)
    sub_df.to_csv(FINAL_SUBTYPE_CSV, index=False, encoding="utf-8")

    # Summary stats
    print("\n=== STAGE 2 HEALTHY ORGAN COUNTER-SCREEN COMPLETE ===")
    print("Safety verdicts across 1,475 patients:")
    print(s1_df["cellgemma_safety_verdict"].value_counts().to_string())
    print("\nMean vital organ toxicity across evaluable patients:")
    for col in ("matched_healthy_max_tox", "vital_heart_tox", "vital_liver_tox", "vital_kidney_tox", "vital_marrow_tox", "vital_brain_tox", "tumor_minus_healthy_margin"):
        vals = s1_df[col].dropna()
        print(f"  {col:30s}: mean={vals.mean():.3f} | max={vals.max():.3f} | n={len(vals)}")


if __name__ == "__main__":
    main()
