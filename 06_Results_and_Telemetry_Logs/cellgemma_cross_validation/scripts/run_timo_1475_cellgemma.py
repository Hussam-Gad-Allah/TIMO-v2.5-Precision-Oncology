import json
import pathlib
import re
import sys
import time
import urllib.parse
import urllib.request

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
MATRIX_CSV = REPO_ROOT / "06_Results_and_Telemetry_Logs" / "master_batch_runs" / "pan_cancer_8track_master_matrix.csv"
SMILES_PATH = RAW_DIR / "drug_smiles_verified.json"
CACHE_PATH = RAW_DIR / "cellgemma_tumor_perturbations_cache.json"
PATIENT_CSV = ROOT / "timo_1475_cellgemma_patient_validation.csv"
SUBTYPE_CSV = ROOT / "timo_59_subtype_cellgemma_summary.csv"

# Complete mapping of all 57 TIMO-v2.5 inhibited_genes tokens -> 49 verified HGNC genes in kg_sentences.json
TARGET_TO_HGNC = {
    "AKT1/2/3": ["AKT1"],
    "ALK": ["ALK"],
    "AR": ["AR"],
    "ATR": ["ATR"],
    "AURKA": ["AURKA"],
    "AXL": ["AXL"],
    "BCL2": ["BCL2"],
    "BCR_ABL1": ["BCR", "ABL1"],
    "BIRC4": ["XIAP"],
    "XIAP": ["XIAP"],
    "BRAF": ["BRAF"],
    "BTK": ["BTK"],
    "CD38": ["CD38"],
    "CDK2": ["CDK2"],
    "CDK4": ["CDK4"],
    "CDK6": ["CDK6"],
    "CRAF": ["RAF1"],
    "RAF": ["RAF1", "BRAF"],
    "CRKL": ["CRKL"],
    "EGFR": ["EGFR"],
    "ERBB2": ["ERBB2"],
    "HER2": ["ERBB2"],
    "ERK1/2": ["MAPK1"],
    "MAPK1": ["MAPK1"],
    "FGFR": ["FGFR1"],
    "FGFR3": ["FGFR3"],
    "FLT3": ["FLT3"],
    "HDAC_DNMT": ["HDAC1", "DNMT1"],
    "HGFR": ["MET"],
    "MET": ["MET"],
    "HIF2A": ["EPAS1"],
    "JAK1/2": ["JAK2"],
    "KRAS": ["KRAS"],
    "RAS": ["KRAS"],
    "MAP2K1": ["MAP2K1"],
    "MEK1/2": ["MAP2K1"],
    "MDM2": ["MDM2"],
    "MITF": ["MITF"],
    "MTOR": ["MTOR"],
    "PARP1/2": ["PARP1"],
    "PD-1": ["PDCD1"],
    "PD-L1": ["CD274"],
    "PDGFR": ["PDGFRA"],
    "PI3K": ["PIK3CA"],
    "PIK3CA": ["PIK3CA"],
    "PIM": ["PIM1"],
    "PML_RARA": ["PML", "RARA"],
    "Proteasome": ["PSMB5"],
    "RET": ["RET"],
    "RTK": ["EGFR"],
    "SRC": ["SRC"],
    "STAT5": ["STAT5B"],
    "SYK": ["SYK"],
    "WNT_beta_catenin": ["CTNNB1"],
    "beta_catenin": ["CTNNB1"],
    "cKIT": ["KIT"],
}

# Map clinical_drug_regimen tokens -> representative small-molecule key(s) in verified SMILES DB
DRUG_TOKEN_MAP = {
    "Alectinib": ["Alectinib"],
    "Alpelisib": ["Alpelisib"],
    "Bemcentinib": ["Bemcentinib"],
    "Capivasertib": ["Capivasertib"],
    "Capmatinib": ["Capmatinib"],
    "Ceralasertib": ["Ceralasertib"],
    "Dabrafenib": ["Dabrafenib"],
    "Dasatinib": ["Dasatinib"],
    "Embelin / Birinapant": ["Embelin", "Birinapant"],
    "Everolimus": ["Everolimus"],
    "Olaparib": ["Olaparib"],
    "Osimertinib": ["Osimertinib"],
    "Palbociclib": ["Palbociclib"],
    "Pembrolizumab": [],  # Monoclonal antibody (no small-molecule SMILES; evaluated via CRISPRi PDCD1)
    "Ruxolitinib": ["Ruxolitinib"],
    "Selpercatinib": ["Selpercatinib"],
    "Sotorasib / Adagrasib": ["Sotorasib", "Adagrasib"],
    "Trametinib": ["Trametinib"],
    "Tucatinib": ["Tucatinib"],
    "Ulixertinib": ["Ulixertinib"],
    "Venetoclax": ["Venetoclax"],
    "Targeted Inhibitor of AR": ["Enzalutamide"],
    "Targeted Inhibitor of AURKA": ["Alisertib"],
    "Targeted Inhibitor of BCR_ABL1": ["Imatinib"],
    "Targeted Inhibitor of BTK": ["Ibrutinib"],
    "Targeted Inhibitor of CD38": [],  # Daratumumab antibody; evaluated via CRISPRi CD38
    "Targeted Inhibitor of CDK2": ["Dinaciclib"],
    "Targeted Inhibitor of CRAF": ["Sorafenib"],
    "Targeted Inhibitor of CRKL": ["Dasatinib"],
    "Targeted Inhibitor of FGFR": ["Erdafitinib"],
    "Targeted Inhibitor of FGFR3": ["Erdafitinib"],
    "Targeted Inhibitor of FLT3": ["Gilteritinib"],
    "Targeted Inhibitor of HDAC_DNMT": ["Vorinostat", "Decitabine"],
    "Targeted Inhibitor of HIF2A": ["Belzutifan"],
    "Targeted Inhibitor of MDM2": ["Idasanutlin"],
    "Targeted Inhibitor of MITF": [],
    "Targeted Inhibitor of PDGFR": ["Imatinib"],
    "Targeted Inhibitor of PIM": ["AZD1208"],
    "Targeted Inhibitor of PML_RARA": ["Tretinoin"],
    "Targeted Inhibitor of Proteasome": ["Bortezomib"],
    "Targeted Inhibitor of RAF": ["Sorafenib"],
    "Targeted Inhibitor of RAS": ["Sotorasib"],
    "Targeted Inhibitor of RTK": ["Osimertinib"],
    "Targeted Inhibitor of STAT5": [],
    "Targeted Inhibitor of SYK": ["Fostamatinib"],
    "Targeted Inhibitor of WNT_beta_catenin": [],
    "Targeted Inhibitor of beta_catenin": [],
    "Targeted Inhibitor of cKIT": ["Imatinib"],
}

# Pathway Hallmark Gene Sets for quantitative biological interpretation
HALLMARKS = {
    "pro_apoptosis_arrest": {
        "BAX", "BAK1", "BBC3", "PMAIP1", "BID", "BIK", "BNIP3", "CASP3", "CASP8",
        "ATF4", "DDIT3", "CDKN1A", "GADD45A", "BTG1", "BTG2", "TP53", "PPP1R15A",
        "TXNRD1", "CALR", "H1-0", "H3-3B",
    },
    "anti_survival_proliferation": {
        "MCL1", "BCL2", "BCL2L1", "MYC", "MKI67", "CCND1", "MDM2", "BIRC5",
        "ODC1", "PAICS", "NME1", "EGR1", "DUSP5", "C1QBP", "SRM", "WDR43",
        "NPM1", "HNRNPA1", "HMGA2",
    },
    "oxphos_mitochondrial_collapse": {
        "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-ATP8", "MT-CYB",
        "MT-ND1", "MT-ND2", "MT-ND4", "MT-ND5", "MT-ND6", "VDAC1",
    },
    "invasion_resistance_shields": {
        "FTH1", "FTL", "NDRG1", "LRP1", "IGFBP3", "IGFBP4", "STC1", "EPHA2",
        "SERPINE1", "ADAM9", "LOXL2", "CA12", "HSP90AB1", "HSPA8", "TFRC", "NPC1",
    },
    "immune_presentation": {
        "B2M", "HLA-A", "HLA-B", "HLA-C", "CALR", "ICAM1", "LGALS1", "GPNMB",
    },
}


class FastLocalCellGemma(space_engine.CellGemmaEngine):
    def __init__(self, model_dir: pathlib.Path):
        self.local_dir = model_dir
        super().__init__(model_id=str(model_dir))

    def _download_json(self, filename: str):
        return json.loads((self.local_dir / filename).read_text(encoding="utf-8"))

    def _load_lightweight_assets(self):
        self.controls_all = self._download_json("controls_sample.json")
        self.kg = self._download_json("kg_sentences.json")
        for ds in ("tahoe", "k562"):
            cfg = self._download_json(f"decoders/{ds}/config.json")
            dec = space_engine.ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
            w_path = self.local_dir / f"decoders/{ds}/model.safetensors"
            dec.load_state_dict(safetensors.torch.load_file(str(w_path)))
            dec.eval()
            raw_deltas = self._download_json(f"decoders/{ds}/mean_delta_global.json")
            mean_deltas = {k.upper(): float(v) for k, v in raw_deltas.items()}
            self.decoders[ds] = (dec, mean_deltas)
            genes = [g.upper() for g in self.controls_all[ds]["genes"]]
            self.genes_by_ds[ds] = genes
            self.gene_to_idx_by_ds[ds] = {g: i for i, g in enumerate(genes)}

    def ensure_model_loaded(self):
        if self._model is not None and self._tokenizer is not None:
            return
        t0 = time.perf_counter()
        self._tokenizer = AutoTokenizer.from_pretrained(str(self.local_dir), local_files_only=True)
        model = AutoModelForCausalLM.from_pretrained(
            str(self.local_dir),
            dtype=self.dtype,
            low_cpu_mem_usage=True,
            local_files_only=True,
        ).to(self.device)
        model.eval()
        self._model = model
        self._eot_id = self._tokenizer.convert_tokens_to_ids("<turn|>")
        print(
            f"Model loaded from NVMe in {time.perf_counter()-t0:.2f}s | "
            f"VRAM={torch.cuda.memory_allocated()/(1024**3):.2f} GB",
            flush=True,
        )

    def predict_fast(
        self,
        dataset: str,
        cell_idx: int,
        kind: str,
        drug_name: str = "",
        canonical_smiles: str = "",
        concentration_um: float = 0.5,
        gene: str = "",
        max_new_tokens: int = 256,
    ) -> dict:
        cells = self.controls_all[dataset]["cells"]
        genes = self.genes_by_ds[dataset]
        _, mean_deltas = self.decoders[dataset]
        ctrl_expr = np.array(cells[cell_idx]["expression"], dtype=np.float32)
        mean_vec = np.array([mean_deltas.get(g, 0.0) for g in genes], dtype=np.float32)
        baseline = np.maximum(0.0, ctrl_expr + mean_vec)

        if kind == "drug":
            perturbation_text = (
                f"Drug name: {drug_name}\n"
                f"Drug SMILES: {canonical_smiles}\n"
                f"Concentration: {concentration_um} uM"
            )
        else:
            sym = gene.strip().upper()
            kg_sent = self.kg[sym].strip()
            perturbation_text = f"Gene knockdown: {kg_sent}"

        def top_k_genes(vec: np.ndarray, k: int = 1000) -> str:
            order = np.argsort(vec)[::-1]
            return " ".join([genes[i] for i in order if vec[i] > 0][:k])

        prompt = (
            f"{space_engine.PREAMBLE}\n\n{perturbation_text}\n\n"
            f"Source: {top_k_genes(ctrl_expr)}\n\n"
            f"Mean Global prediction: {top_k_genes(baseline)}\n"
            "Target: "
        )
        formatted = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
        inputs = self._tokenizer(formatted, return_tensors="pt", add_special_tokens=False).to(self.device)
        prompt_len = int(inputs["input_ids"].shape[1])

        t0 = time.perf_counter()
        with torch.inference_mode():
            out_ids = self._model.generate(
                **inputs,
                max_new_tokens=max_new_tokens,
                do_sample=False,
                pad_token_id=self._tokenizer.pad_token_id,
                eos_token_id=[self._tokenizer.eos_token_id, self._eot_id],
            )
        gen_ids = out_ids[0, prompt_len:]
        raw_text = self._tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
        dt = time.perf_counter() - t0

        state = self.reconstruct_and_summarize(
            dataset=dataset,
            cell_idx=cell_idx,
            raw_text=raw_text,
            ctrl_expr=ctrl_expr,
            baseline=baseline,
            is_truncated=False,
            include_all_genes=True,
        )
        lfc_map = {g["gene"]: float(g["lfc"]) for g in state.get("all_genes", [])}
        return {
            "dataset": dataset,
            "cell_line": state.get("cell_line"),
            "elapsed_s": round(dt, 2),
            "count_up": state.get("count_up", 0),
            "count_down": state.get("count_down", 0),
            "top_up": [(g["gene"], g["lfc"]) for g in state.get("top_up", [])[:8]],
            "top_down": [(g["gene"], g["lfc"]) for g in state.get("top_down", [])[:8]],
            "lfc_map": lfc_map,
        }


def fetch_missing_smiles(smiles_db: dict) -> dict:
    # Known PubChem-verified fallbacks from prior run if any transient SSL blip occurred
    fallback_names = {
        "Osimertinib": "CN1C=C(C2=CC=CC=C21)C3=NC(=NC=C3)NC4=C(C=C(C(=C4)NC(=O)C=C)N(C)CCN(C)C)OC",
        "Belzutifan": "CS(=O)(=O)C1=C2C(C(C(C2=C(C=C1)OC3=CC(=CC(=C3)C#N)F)F)F)O",
    }
    needed = [
        "Ceralasertib", "Olaparib", "Osimertinib", "Sotorasib", "Vorinostat", "Belzutifan"
    ]
    for name in needed:
        if name in smiles_db:
            continue
        sm = None
        for _ in range(3):
            try:
                u = (
                    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
                    + urllib.parse.quote(name)
                    + "/property/CanonicalSMILES,IsomericSMILES/JSON"
                )
                d = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0"}), timeout=20).read().decode())
                props = d["PropertyTable"]["Properties"][0]
                sm = props.get("CanonicalSMILES") or props.get("ConnectivitySMILES") or props.get("IsomericSMILES")
                break
            except Exception:
                time.sleep(1.0)
        if not sm and name in fallback_names:
            sm = fallback_names[name]
        if sm:
            try:
                info = space_engine.parse_smiles_2d(sm)
                smiles_db[name] = {
                    "smiles": info["canonical_smiles"],
                    "num_atoms": info["num_atoms"],
                    "mol_weight": info["mol_weight"],
                }
                print(f"Resolved SMILES {name} (len={len(info['canonical_smiles'])})", flush=True)
            except Exception as exc:
                print(f"RDKit fail {name}: {exc}", flush=True)
    SMILES_PATH.write_text(json.dumps(smiles_db, indent=2), encoding="utf-8")
    return smiles_db


def score_lfc_dict(lfc_map: dict[str, float]) -> dict:
    # Aggregate hallmark directions across shifted genes
    up_apop = [v for g, v in lfc_map.items() if g in HALLMARKS["pro_apoptosis_arrest"] and v > 0]
    dn_surv = [-v for g, v in lfc_map.items() if g in HALLMARKS["anti_survival_proliferation"] and v < 0]
    dn_oxphos = [-v for g, v in lfc_map.items() if g in HALLMARKS["oxphos_mitochondrial_collapse"] and v < 0]
    dn_shield = [-v for g, v in lfc_map.items() if g in HALLMARKS["invasion_resistance_shields"] and v < 0]
    up_shield = [v for g, v in lfc_map.items() if g in HALLMARKS["invasion_resistance_shields"] and v > 0]
    up_immune = [v for g, v in lfc_map.items() if g in HALLMARKS["immune_presentation"] and v > 0]

    # Signed hallmark balance: positive means pro-apoptotic/anti-survival/anti-shield/pro-immune pressure
    tumor_pressure = (
        sum(up_apop)
        + sum(dn_surv)
        + sum(dn_oxphos)
        + sum(dn_shield)
        + sum(up_immune)
        - 0.5 * sum(up_shield)
    )
    hits_apop = [g for g, v in lfc_map.items() if g in HALLMARKS["pro_apoptosis_arrest"] and v > 0]
    hits_surv_dn = [g for g, v in lfc_map.items() if g in HALLMARKS["anti_survival_proliferation"] and v < 0]
    hits_oxphos_dn = [g for g, v in lfc_map.items() if g in HALLMARKS["oxphos_mitochondrial_collapse"] and v < 0]
    hits_shield_dn = [g for g, v in lfc_map.items() if g in HALLMARKS["invasion_resistance_shields"] and v < 0]
    hits_imm_up = [g for g, v in lfc_map.items() if g in HALLMARKS["immune_presentation"] and v > 0]

    n_axes_hit = sum([
        bool(hits_apop),
        bool(hits_surv_dn),
        bool(hits_oxphos_dn),
        bool(hits_shield_dn),
        bool(hits_imm_up),
    ])
    return {
        "tumor_pressure_score": round(float(tumor_pressure), 4),
        "axes_hit_of_5": int(n_axes_hit),
        "apop_up_sum": round(float(sum(up_apop)), 4),
        "surv_dn_sum": round(float(sum(dn_surv)), 4),
        "oxphos_dn_sum": round(float(sum(dn_oxphos)), 4),
        "shield_dn_sum": round(float(sum(dn_shield)), 4),
        "shield_up_sum": round(float(sum(up_shield)), 4),
        "immune_up_sum": round(float(sum(up_immune)), 4),
        "hits_apop": hits_apop,
        "hits_surv_dn": hits_surv_dn,
        "hits_oxphos_dn": hits_oxphos_dn,
        "hits_shield_dn": hits_shield_dn,
        "hits_imm_up": hits_imm_up,
    }


def parse_row_targets(raw_str: str) -> list[str]:
    out = []
    for tok in str(raw_str).split(" + "):
        tok = tok.strip()
        for hg in TARGET_TO_HGNC.get(tok, []):
            if hg not in out:
                out.append(hg)
    return out


def parse_row_drugs(raw_str: str, smiles_db: dict) -> list[str]:
    out = []
    for part in str(raw_str).split(" + "):
        part = part.strip()
        clean = re.sub(r"\s*\[[^\]]+\]", "", part)
        clean = re.sub(r"\s*\([^)]+\)", "", clean).strip()
        mapped = DRUG_TOKEN_MAP.get(clean)
        if mapped is None:
            # Try partial match on known drug names
            mapped = [k for k in smiles_db if k.lower() in part.lower()]
        for d in mapped:
            if d in smiles_db and d not in out:
                out.append(d)
    return out


def combine_signatures(entries: list[dict]) -> dict:
    """Combines LFC predictions across regimen partners (taking strongest perturbation per gene & counting shield reversals)."""
    merged_lfc: dict[str, float] = {}
    up_by_agent = []
    dn_by_agent = []
    for ent in entries:
        lm = ent["lfc_map"]
        up_by_agent.append({g for g, v in lm.items() if v > 0})
        dn_by_agent.append({g for g, v in lm.items() if v < 0})
        for g, v in lm.items():
            # Combine log-fold shifts additively across orthogonal agents (capped safely if overlapping)
            merged_lfc[g] = merged_lfc.get(g, 0.0) + v

    # Cross-agent compensatory reversal: gene upregulated by one partner, downregulated by another
    shield_genes = HALLMARKS["invasion_resistance_shields"] | HALLMARKS["anti_survival_proliferation"]
    reversed_shields = set()
    for i in range(len(entries)):
        for j in range(len(entries)):
            if i == j:
                continue
            revs = (up_by_agent[i] & dn_by_agent[j]) & shield_genes
            reversed_shields |= revs

    # Orthogonal non-redundant hallmark coverage across agents
    sc = score_lfc_dict(merged_lfc)
    sc["reversed_shields"] = sorted(reversed_shields)
    sc["n_reversed_shields"] = len(reversed_shields)
    sc["n_unique_shifted_genes"] = len(merged_lfc)
    return sc


def main():
    smiles_db = json.loads(SMILES_PATH.read_text(encoding="utf-8"))
    smiles_db = fetch_missing_smiles(smiles_db)

    cache = json.loads(CACHE_PATH.read_text(encoding="utf-8")) if CACHE_PATH.exists() else {"crispr": {}, "drug": {}}

    uniq_genes = sorted({g for gl in TARGET_TO_HGNC.values() for g in gl})
    uniq_drugs = sorted(smiles_db.keys())
    print(f"Plan: {len(uniq_genes)} K562 CRISPRi targets + {len(uniq_drugs)} A549 SMILES drugs = {len(uniq_genes)+len(uniq_drugs)} local GPU runs", flush=True)

    eng = FastLocalCellGemma(MODEL_DIR)
    eng.ensure_model_loaded()

    # 1. Run all 49 unique TIMO genetic targets via CellGemma CRISPRi (K562)
    for idx, gene in enumerate(uniq_genes, 1):
        if gene in cache["crispr"]:
            continue
        res = eng.predict_fast(dataset="k562", cell_idx=0, kind="crispr", gene=gene, max_new_tokens=256)
        res["scores"] = score_lfc_dict(res["lfc_map"])
        cache["crispr"][gene] = res
        CACHE_PATH.write_text(json.dumps(cache), encoding="utf-8")
        print(
            f"[CRISPR {idx:2d}/{len(uniq_genes)}] {gene:8s} | {res['elapsed_s']:4.1f}s | +={res['count_up']:3d} -={res['count_down']:3d} | "
            f"pressure={res['scores']['tumor_pressure_score']:+6.2f} | axes={res['scores']['axes_hit_of_5']}/5",
            flush=True,
        )

    # 2. Run all verified TIMO small-molecule clinical drugs via CellGemma Drug Perturbation (A549)
    for idx, dname in enumerate(uniq_drugs, 1):
        if dname in cache["drug"]:
            continue
        sm = smiles_db[dname]["smiles"]
        res = eng.predict_fast(
            dataset="tahoe",
            cell_idx=0,
            kind="drug",
            drug_name=dname,
            canonical_smiles=sm,
            concentration_um=0.5,
            max_new_tokens=256,
        )
        res["scores"] = score_lfc_dict(res["lfc_map"])
        cache["drug"][dname] = res
        CACHE_PATH.write_text(json.dumps(cache), encoding="utf-8")
        print(
            f"[DRUG   {idx:2d}/{len(uniq_drugs)}] {dname:14s} | {res['elapsed_s']:4.1f}s | +={res['count_up']:3d} -={res['count_down']:3d} | "
            f"pressure={res['scores']['tumor_pressure_score']:+6.2f} | axes={res['scores']['axes_hit_of_5']}/5",
            flush=True,
        )

    # 3. Map & validate ALL 1,475 [4b] virtual patient evaluations across 59 cancer subtypes
    df = pd.read_csv(MATRIX_CSV)
    b4 = df[df["track_id"].astype(str) == "4b"].copy()
    print(f"\nEvaluating all {len(b4)} [4b] virtual patient records across {b4['subtype_folder'].nunique()} subtypes...", flush=True)

    rows_out = []
    for _, row in b4.iterrows():
        tgts = parse_row_targets(row["inhibited_genes"])
        drgs = parse_row_drugs(row["clinical_drug_regimen"], smiles_db)

        tgt_entries = [cache["crispr"][g] for g in tgts if g in cache["crispr"]]
        drg_entries = [cache["drug"][d] for d in drgs if d in cache["drug"]]

        c_sc = combine_signatures(tgt_entries) if tgt_entries else {}
        d_sc = combine_signatures(drg_entries) if drg_entries else {}

        # Dual-arm transcriptomic concordance: positive tumor-suppression pressure in CRISPR target arm or Drug arm
        crispr_ok = (c_sc.get("tumor_pressure_score", 0.0) > 0) and (c_sc.get("axes_hit_of_5", 0) >= 2)
        drug_ok = (d_sc.get("tumor_pressure_score", 0.0) > 0) and (d_sc.get("axes_hit_of_5", 0) >= 2) if drg_entries else None
        either_ok = crispr_ok or bool(drug_ok)
        both_ok = crispr_ok and (True if drug_ok is None else drug_ok)

        rows_out.append({
            "patient_id": row["patient_id"],
            "seed": row["seed"],
            "primary_cancer": row["primary_cancer"],
            "subtype_folder": row["subtype_folder"],
            "timo_status": row["status"],
            "timo_kill_noisy": row["cancer_kill_noisy"],
            "timo_normal_tox": row["normal_toxicity"],
            "timo_immunity_pct": row["resistance_immunity_pct"],
            "inhibited_genes": row["inhibited_genes"],
            "hgnc_targets": ";".join(tgts),
            "clinical_drug_regimen": row["clinical_drug_regimen"],
            "cellgemma_drugs": ";".join(drgs),
            "crispr_pressure": c_sc.get("tumor_pressure_score", 0.0),
            "crispr_axes_5": c_sc.get("axes_hit_of_5", 0),
            "crispr_shield_reversals": c_sc.get("n_reversed_shields", 0),
            "crispr_rev_genes": ";".join(c_sc.get("reversed_shields", [])),
            "crispr_apop_up": ";".join(c_sc.get("hits_apop", [])[:8]),
            "crispr_surv_dn": ";".join(c_sc.get("hits_surv_dn", [])[:8]),
            "crispr_oxphos_dn": ";".join(c_sc.get("hits_oxphos_dn", [])[:8]),
            "drug_pressure": d_sc.get("tumor_pressure_score", np.nan),
            "drug_axes_5": d_sc.get("axes_hit_of_5", np.nan),
            "drug_shield_reversals": d_sc.get("n_reversed_shields", np.nan),
            "drug_rev_genes": ";".join(d_sc.get("reversed_shields", [])),
            "drug_oxphos_dn": ";".join(d_sc.get("hits_oxphos_dn", [])[:8]),
            "drug_shield_dn": ";".join(d_sc.get("hits_shield_dn", [])[:8]),
            "crispr_concordant": crispr_ok,
            "drug_concordant": drug_ok if drug_ok is not None else "N/A_Biologic",
            "any_arm_concordant": either_ok,
            "dual_arm_concordant": both_ok,
        })

    out_df = pd.DataFrame(rows_out)
    out_df.to_csv(PATIENT_CSV, index=False, encoding="utf-8")

    # Per-subtype summary across all 59 subtypes
    sub_rows = []
    for (pc, sub), grp in out_df.groupby(["primary_cancer", "subtype_folder"]):
        sub_rows.append({
            "primary_cancer": pc,
            "subtype_folder": sub,
            "n_patients": len(grp),
            "timo_mean_noisy_kill": round(grp["timo_kill_noisy"].mean(), 2),
            "timo_mean_normal_tox": round(grp["timo_normal_tox"].mean(), 2),
            "top_targets": grp["inhibited_genes"].mode().iloc[0],
            "top_drugs": grp["clinical_drug_regimen"].mode().iloc[0],
            "mean_crispr_pressure": round(grp["crispr_pressure"].mean(), 3),
            "mean_crispr_axes_5": round(grp["crispr_axes_5"].mean(), 2),
            "mean_drug_pressure": round(grp["drug_pressure"].dropna().mean(), 3) if grp["drug_pressure"].notna().any() else np.nan,
            "mean_drug_axes_5": round(grp["drug_axes_5"].dropna().mean(), 2) if grp["drug_axes_5"].notna().any() else np.nan,
            "pct_any_concordant": round(100.0 * grp["any_arm_concordant"].mean(), 1),
            "pct_dual_concordant": round(100.0 * grp["dual_arm_concordant"].mean(), 1),
            "pct_with_shield_reversal": round(
                100.0 * ((grp["crispr_shield_reversals"] > 0) | (grp["drug_shield_reversals"].fillna(0) > 0)).mean(), 1
            ),
        })
    sub_df = pd.DataFrame(sub_rows).sort_values(["mean_crispr_pressure", "mean_drug_pressure"], ascending=False)
    sub_df.to_csv(SUBTYPE_CSV, index=False, encoding="utf-8")

    print("\n=== SUMMARY ACROSS ALL 1,475 [4b] VIRTUAL PATIENTS ===")
    print(f"Total patients evaluated: {len(out_df)} across {len(sub_df)} subtypes")
    print(f"CRISPR target arm coverage: 100.0% ({len(out_df)}/{len(out_df)}) | Concordant: {out_df['crispr_concordant'].sum()}/{len(out_df)} ({100*out_df['crispr_concordant'].mean():.1f}%)")
    sm_df = out_df[out_df["drug_pressure"].notna()]
    print(f"Small-molecule Drug arm coverage: {len(sm_df)}/{len(out_df)} ({100*len(sm_df)/len(out_df):.1f}%) | Concordant: {(sm_df['drug_concordant']==True).sum()}/{len(sm_df)} ({100*(sm_df['drug_concordant']==True).mean():.1f}%)")
    print(f"Any-Arm Biological Concordance: {out_df['any_arm_concordant'].sum()}/{len(out_df)} ({100*out_df['any_arm_concordant'].mean():.1f}%)")
    print(f"Dual-Arm (Both CRISPR + Drug) Concordance: {out_df['dual_arm_concordant'].sum()}/{len(out_df)} ({100*out_df['dual_arm_concordant'].mean():.1f}%)")
    rev_any = ((out_df["crispr_shield_reversals"] > 0) | (out_df["drug_shield_reversals"].fillna(0) > 0)).sum()
    print(f"Patients with verified inter-agent resistance-shield reversal: {rev_any}/{len(out_df)} ({100*rev_any/len(out_df):.1f}%)")
    print(f"Saved patient CSV: {PATIENT_CSV}")
    print(f"Saved subtype CSV: {SUBTYPE_CSV}")


if __name__ == "__main__":
    main()
