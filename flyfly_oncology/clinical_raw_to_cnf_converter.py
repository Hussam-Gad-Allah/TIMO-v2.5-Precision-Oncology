#!/usr/bin/env python3
"""
Clinical Raw Data to DIMACS 3-CNF Converter & Application Bridge.
Part of the TIMO v2 Precision Oncology Dissertation Suite.

Features:
1. Dual-Check & Convert Workflow:
   - Checks if 'cnf/' folder already exists in the dataset path and contains valid CNF files.
   - If YES: Reports CNF availability and opens CNF directly.
   - If NO: Reads patient raw JSON profiles from 'raw_data/', creates 'cnf/' subfolder
     in that exact directory, translates each patient's molecular profile and Boolean rules
     into equisatisfiable Tseitin 3-CNF DIMACS format, and outputs .cnf and .mapping.json.
2. Universal Engine Integration:
   - Works seamlessly with MiniSat 2.2, CaDiCaL 1.5.3, Glucose 4.0, and Drosophila Connectome SNN.
3. Interactive CLI & Batch Conversion API.
"""

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Fix UTF-8 encoding
if hasattr(sys.stdout, "reconfigure"):
    try:
        sys.stdout.reconfigure(encoding="utf-8")
        sys.stderr.reconfigure(encoding="utf-8")
    except Exception:
        pass

# Ensure root paths are resolvable
ROOT_DIR = Path(__file__).resolve().parent.parent
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))

from flyfly_oncology.tseitin_cnf_encoder import TseitinCNFEncoder


class ClinicalRawToCNFConverter:
    """Manages the verification, ingestion, and Tseitin 3-CNF conversion of raw clinical patient data."""

    def __init__(self, verbose: bool = True):
        self.verbose = verbose

    def check_and_prepare_dataset(
        self,
        dataset_dir: Path,
        base_model_dict: Optional[Dict] = None,
        force_reconvert: bool = False
    ) -> Tuple[bool, Path, List[Path]]:
        """
        Inspects dataset directory.
        Returns:
            (already_converted: bool, cnf_dir: Path, list_of_cnf_files: List[Path])
        """
        dataset_dir = Path(dataset_dir)
        cnf_dir = dataset_dir / "cnf"
        raw_dir = dataset_dir / "raw_data"

        # Check if already converted
        if cnf_dir.exists() and not force_reconvert:
            existing_cnfs = sorted(list(cnf_dir.glob("*.cnf")))
            if len(existing_cnfs) > 0:
                if self.verbose:
                    print(f"[CNF CHECK] Status: ALREADY CONVERTED.")
                    print(f"[CNF CHECK] Found {len(existing_cnfs)} pre-compiled CNF files in: {cnf_dir}")
                    print(f"[CNF CHECK] Action: Opening CNF directly for solver execution.")
                return True, cnf_dir, existing_cnfs

        # Not converted yet: Check for raw data
        if not raw_dir.exists():
            # Check if JSON files are in dataset_dir itself
            candidate_files = sorted(list(dataset_dir.glob("PT_*.json")) or list(dataset_dir.glob("*_pt*.json")))
            if candidate_files:
                raw_dir = dataset_dir
            else:
                raise FileNotFoundError(
                    f"Neither compiled 'cnf/' nor raw patient profiles found in: {dataset_dir}"
                )

        raw_patient_files = sorted(list(raw_dir.glob("PT_*.json")) or list(raw_dir.glob("*_pt*.json")))
        if not raw_patient_files:
            raise FileNotFoundError(f"No raw patient JSON files found in {raw_dir}")

        if self.verbose:
            print(f"[CNF CHECK] Status: NOT CONVERTED YET.")
            print(f"[CNF CHECK] Detected {len(raw_patient_files)} raw patient profiles in: {raw_dir}")
            print(f"[CNF CONVERTER] Action: Initializing Tseitin 3-CNF conversion pipeline...")

        # Create cnf/ subfolder in the exact same directory
        cnf_dir.mkdir(parents=True, exist_ok=True)
        converted_cnfs = []

        for p_file in raw_patient_files:
            with open(p_file, "r", encoding="utf-8") as f:
                patient_data = json.load(f)

            pt_id = patient_data.get("patient_id") or p_file.stem
            pinned = patient_data.get("pinned_states") or patient_data.get("pinned") or {}

            # Use base_model_dict from patient_data if present, else fallback
            m_rules = patient_data.get("boolean_network_model") or base_model_dict
            if not m_rules:
                # Build default oncogenic circuit from pinned
                m_rules = self._synthesize_minimal_model(patient_data)

            # Build model instance for Tseitin encoder (preserve both 1 and 0 biological pins)
            m_copy = dict(m_rules)
            pos_pins = [
                k for k, v in pinned.items()
                if v == 1 and k not in ("Apoptosis", "Proliferation") and k in m_copy.get("rules", {})
            ]
            neg_pins = [
                k for k, v in pinned.items()
                if v == 0 and k not in ("Apoptosis", "Proliferation") and k in m_copy.get("rules", {})
            ]
            m_copy["stimuli"] = pos_pins if pos_pins else list(m_copy.get("stimuli", []))
            m_copy["negative_stimuli"] = neg_pins
            m_copy["phenotypes"] = {
                "cancer_state": {"Proliferation": 1, "Apoptosis": 0},
                "curative_state": {k: v for k, v in pinned.items() if k in ("Apoptosis", "Proliferation")}
            }

            encoder = TseitinCNFEncoder(m_copy)
            out_cnf = cnf_dir / f"{pt_id}.cnf"
            out_map = cnf_dir / f"{pt_id}.mapping.json"
            encoder.export_dimacs(out_cnf, out_map)
            converted_cnfs.append(out_cnf)

            if self.verbose:
                print(f"  -> Converted: {pt_id:<40} | CNF: {out_cnf.name}")

        if self.verbose:
            print(f"[CNF CONVERTER] Success: Generated {len(converted_cnfs)} DIMACS CNF files in: {cnf_dir}\n")

        return False, cnf_dir, converted_cnfs

    def _synthesize_minimal_model(self, patient_data: Dict) -> Dict:
        """Synthesizes a biological signaling logic graph from patient metadata if standalone model not embedded."""
        cancer_type = patient_data.get("cancer_type", "Pan_Cancer")
        primary_mutation = patient_data.get("genetic_mutation", "Driver_Mut")
        targets = patient_data.get("druggable_targets", ["PI3K", "AKT", "MEK", "ERK", "BCL2", "MCL1", "HDAC"])

        rules = {
            "Driver_Stim": "Driver_Stim",
            "Chemo_Stress": "Chemo_Stress",
            "Survival_Signal": "Driver_Stim and not (PI3K or AKT or MEK)",
            "Apoptosis": "(Chemo_Stress or not Survival_Signal) and not (BCL2 or MCL1)",
            "Proliferation": "Survival_Signal and not Apoptosis"
        }
        for t in targets:
            if t not in rules:
                rules[t] = f"Driver_Stim and not Drug_{t}"
                rules[f"Drug_{t}"] = f"Drug_{t}"

        return {
            "name": f"Dynamic Model for {cancer_type} ({primary_mutation})",
            "rules": rules,
            "drug_targets": targets,
            "phenotypes": {"cancer_state": {"Proliferation": 1, "Apoptosis": 0}, "curative_state": {"Proliferation": 0, "Apoptosis": 1}}
        }


def main():
    parser = argparse.ArgumentParser(description="Clinical Raw to CNF Converter")
    parser.add_argument("--dataset", type=str, required=True, help="Path to patient dataset directory")
    parser.add_argument("--force", action="store_true", help="Force reconversion even if CNF exists")
    args = parser.parse_args()

    converter = ClinicalRawToCNFConverter(verbose=True)
    dpath = Path(args.dataset)
    if not dpath.exists():
        print(f"Error: Path {dpath} does not exist.")
        sys.exit(1)

    already_done, cnf_dir, files = converter.check_and_prepare_dataset(dpath, force_reconvert=args.force)
    print(f"Result: {'Reused Existing' if already_done else 'Newly Converted'} | Files: {len(files)}")


if __name__ == "__main__":
    main()
