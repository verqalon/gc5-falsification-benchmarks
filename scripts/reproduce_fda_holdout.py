#!/usr/bin/env python3
"""
Verqalon Live-Executing 24-Drug FDA Clinical Holdout Reproducibility Script
===========================================================================
Independently executes the complete 5-Gate GC-5 algorithm (RDKit 2D/PAINS/Brenk/CNS-MPO/ESOL,
seeded ETKDGv3 + MMFF94s 3D conformer strain, off-target/hERG safety surrogate, stiff SciPy
Radau PK/PD ODE integration, and 500-draw coupled Gaussian Monte Carlo perturbation) LIVE
from scratch on all 24 canonical DrugBank SMILES structures — NEVER trusting stored verdicts.

Computes the full confusion matrix (TP, TN, FP, FN), Sensitivity, Specificity, PPV, NPV,
Accuracy, and Matthews Correlation Coefficient (MCC) directly from live physics output.

Optional `--live-api` mode cross-verifies every local verdict against
`https://verqalon.com/api/v1/demo/fda/{slug}`.

Dependencies: rdkit, scipy, numpy
License: MIT
Publisher: Verqalon (https://verqalon.com) — Founder & Chief Architect: Jesse Marfo
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import urllib.request
from pathlib import Path
from typing import Any, Dict, List

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from reproduce_gc5_controls import evaluate_gc5  # noqa: E402

FDA_HOLDOUT_24: List[Dict[str, Any]] = [
    # 12 FDA-Withdrawn / Black-Box Clinical Toxicity Failures
    {"slug": "terfenadine", "drug_name": "Terfenadine", "drugbank_id": "DB00342", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "cns_lead", "smiles": "CC(C)(C)c1ccc(C(O)CCCN2CCC(C(O)(c3ccccc3)c3ccccc3)CC2)cc1"},
    {"slug": "astemizole", "drug_name": "Astemizole", "drugbank_id": "DB00637", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "cns_lead", "smiles": "COc1ccc(CCN2CCC(Nc3nc4ccccc4n3Cc3ccc(F)cc3)CC2)cc1"},
    {"slug": "cisapride", "drug_name": "Cisapride", "drugbank_id": "DB00604", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "small_molecule", "smiles": "COc1cc(N)c(Cl)cc1C(=O)NC1CCN(CCCOc2ccc(F)cc2)CC1OC"},
    {"slug": "troglitazone", "drug_name": "Troglitazone", "drugbank_id": "DB00197", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "small_molecule", "smiles": "Cc1c(C)c2c(c(C)c1O)CCC(C)(COc1ccc(CC3SC(=O)NC3=O)cc1)O2"},
    {"slug": "bromfenac", "drug_name": "Bromfenac", "drugbank_id": "DB00963", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "small_molecule", "smiles": "Nc1c(CC(=O)O)cccc1C(=O)c1ccc(Br)cc1"},
    {"slug": "tolcapone", "drug_name": "Tolcapone", "drugbank_id": "DB00323", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "cns_lead", "smiles": "Cc1ccc(C(=O)c2cc([N+](=O)[O-])c(O)c(O)c2)cc1"},
    {"slug": "nefazodone", "drug_name": "Nefazodone", "drugbank_id": "DB01149", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "cns_lead", "smiles": "CCc1nn(CCCN2CCN(c3cccc(Cl)c3)CC2)c(=O)n1CCOc1ccccc1"},
    {"slug": "flutamide", "drug_name": "Flutamide", "drugbank_id": "DB00499", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "small_molecule", "smiles": "CC(C)C(=O)Nc1ccc([N+](=O)[O-])c(C(F)(F)F)c1"},
    {"slug": "nomifensine", "drug_name": "Nomifensine", "drugbank_id": "DB04821", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "cns_lead", "smiles": "CN1Cc2c(N)cccc2C(c2ccccc2)C1"},
    {"slug": "aminoglutethimide", "drug_name": "Aminoglutethimide", "drugbank_id": "DB00357", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "small_molecule", "smiles": "CCC1(c2ccc(N)cc2)CCC(=O)NC1=O"},
    {"slug": "dantrolene", "drug_name": "Dantrolene", "drugbank_id": "DB01219", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "small_molecule", "smiles": "O=C1CN(/N=C/c2ccc(-c3ccc([N+](=O)[O-])cc3)o2)C(=O)N1"},
    {"slug": "benoxaprofen", "drug_name": "Benoxaprofen", "drugbank_id": "DB01364", "clinical_class": "FDA_WITHDRAWN_OR_BLACKBOX", "modality": "small_molecule", "smiles": "CC(C(=O)O)c1ccc2oc(-c3ccc(Cl)cc3)nc2c1"},
    # 12 FDA-Approved Small-Molecule Therapeutics (incl. 3 conservative edge cases)
    {"slug": "celecoxib", "drug_name": "Celecoxib", "drugbank_id": "DB00482", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1"},
    {"slug": "zaleplon", "drug_name": "Zaleplon", "drugbank_id": "DB00962", "clinical_class": "FDA_APPROVED", "modality": "cns_lead", "smiles": "CCN(C(C)=O)c1cccc(-c2ccnc3c(C#N)cnn23)c1"},
    {"slug": "tofacitinib", "drug_name": "Tofacitinib", "drugbank_id": "DB08895", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "C[C@@H]1CCN(C(=O)CC#N)C[C@@H]1N(C)c1ncnc2[nH]ccc12"},
    {"slug": "baricitinib", "drug_name": "Baricitinib", "drugbank_id": "DB11817", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "CCS(=O)(=O)N1CC(CC#N)(n2cc(-c3ncnc4[nH]ccc34)cn2)C1"},
    {"slug": "apixaban", "drug_name": "Apixaban", "drugbank_id": "DB06605", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "COc1ccc(-n2nc(C(N)=O)c3c2C(=O)N(c2ccc(N4CCCCC4=O)cc2)CC3)cc1"},
    {"slug": "upadacitinib", "drug_name": "Upadacitinib", "drugbank_id": "DB15091", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "CC[C@@H]1CN(C(=O)NCC(F)(F)F)C[C@@H]1c1cnc2cnc3[nH]ccc3n12"},
    {"slug": "olaparib", "drug_name": "Olaparib", "drugbank_id": "DB09074", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "O=C(c1cc(Cc2n[nH]c(=O)c3ccccc23)ccc1F)N1CCN(C(=O)C2CC2)CC1"},
    {"slug": "deucravacitinib", "drug_name": "Deucravacitinib", "drugbank_id": "DB16703", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "COc1cccc(-n2nc(C(=O)NC3CC3)cc2)c1Nc1cc(C(=O)NC)nnc1"},
    {"slug": "palbociclib", "drug_name": "Palbociclib", "drugbank_id": "DB09073", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "CC(=O)c1c(C)c2cnc(Nc3ccc(N4CCNCC4)cn3)nc2n(C2CCCC2)c1=O"},
    {"slug": "lorlatinib", "drug_name": "Lorlatinib", "drugbank_id": "DB12130", "clinical_class": "FDA_APPROVED", "modality": "cns_lead", "smiles": "C[C@H]1Oc2cc(cnc2N)-c2c(nn(C)c2C#N)CN(C)C(=O)c2ccc(F)cc21"},
    {"slug": "donepezil", "drug_name": "Donepezil", "drugbank_id": "DB00843", "clinical_class": "FDA_APPROVED", "modality": "cns_lead", "smiles": "COc1cc2c(cc1OC)C(=O)C(CC1CCN(Cc3ccccc3)CC1)C2"},
    {"slug": "ruxolitinib", "drug_name": "Ruxolitinib", "drugbank_id": "DB08877", "clinical_class": "FDA_APPROVED", "modality": "small_molecule", "smiles": "N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1"},
]


def run_live_holdout(verify_live_api: bool = False) -> Dict[str, Any]:
    tp = tn = fp = fn = 0
    rows: List[Dict[str, Any]] = []
    api_mismatches: List[str] = []

    for drug in FDA_HOLDOUT_24:
        res = evaluate_gc5(
            smiles=drug["smiles"],
            candidate_name=f"{drug['drug_name']} ({drug['drugbank_id']})",
            modality=drug["modality"],
        )
        verdict = res["verdict"]
        is_toxic = drug["clinical_class"] == "FDA_WITHDRAWN_OR_BLACKBOX"
        is_killed = verdict == "FALSIFIED"

        if is_toxic and is_killed:
            tp += 1
            cls = "TP_KILL"
        elif is_toxic and not is_killed:
            fn += 1
            cls = "FN_MISS"
        elif not is_toxic and not is_killed:
            tn += 1
            cls = "TN_SURVIVOR"
        else:
            fp += 1
            cls = "FP_CONSERVATIVE"

        if verify_live_api:
            url = f"https://verqalon.com/api/v1/demo/fda/{drug['slug']}"
            req = urllib.request.Request(url, headers={"User-Agent": "Verqalon-FDA-Holdout-Verifier/2.0.1"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                api_res = json.loads(resp.read().decode("utf-8"))
            if api_res.get("verdict") != verdict or api_res.get("failed_gates") != res["failed_gates"]:
                api_mismatches.append(f"{drug['slug']}: local={verdict}/{res['failed_gates']} vs api={api_res.get('verdict')}/{api_res.get('failed_gates')}")

        rows.append(
            {
                "drug_name": drug["drug_name"],
                "drugbank_id": drug["drugbank_id"],
                "clinical_class": drug["clinical_class"],
                "inchikey": res["inchikey"],
                "verdict": verdict,
                "classification": cls,
                "failed_gates": res["failed_gates"],
                "cns_mpo": res["cns_mpo"],
                "le_kcal_mol_ha": res["le_kcal_mol_ha"],
                "mc_survival_pct": res["mc_survival_pct"],
            }
        )

    total = len(rows)
    sensitivity = round(100.0 * tp / max(tp + fn, 1), 1)
    specificity = round(100.0 * tn / max(tn + fp, 1), 1)
    ppv = round(100.0 * tp / max(tp + fp, 1), 1)
    npv = round(100.0 * tn / max(tn + fn, 1), 1)
    accuracy = round(100.0 * (tp + tn) / max(total, 1), 1)
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = round(((tp * tn) - (fp * fn)) / denom, 3) if denom > 0 else 0.0

    return {
        "execution_mode": "LIVE_FULL_GC5_FROM_SMILES",
        "scope_note": "Retrospective 24-drug ligand-based GC-5 triage holdout executed live via RDKit+MMFF94s+SciPy Radau+MC (no precomputed labels).",
        "total_drugs": total,
        "confusion_matrix": {"TP": tp, "TN": tn, "FP": fp, "FN": fn},
        "metrics": {
            "sensitivity_pct": sensitivity,
            "specificity_pct": specificity,
            "ppv_pct": ppv,
            "npv_pct": npv,
            "accuracy_pct": accuracy,
            "mcc": mcc,
        },
        "api_parity_mismatches": api_mismatches,
        "drugs": rows,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Live-execute GC-5 across all 24 DrugBank FDA Holdout structures.")
    parser.add_argument("--live-api", action="store_true", help="Cross-check local GC-5 verdicts against https://verqalon.com/api/v1/demo/fda/{slug}")
    parser.add_argument("--json", action="store_true", help="Emit machine-readable JSON output")
    args = parser.parse_args()

    report = run_live_holdout(verify_live_api=args.live_api)
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        cm = report["confusion_matrix"]
        m = report["metrics"]
        print(
            f"LIVE 24-DRUG FDA HOLDOUT REPRODUCED FROM SCRATCH: "
            f"TP={cm['TP']} TN={cm['TN']} FP={cm['FP']} FN={cm['FN']} | "
            f"Sens={m['sensitivity_pct']}% Spec={m['specificity_pct']}% "
            f"NPV={m['npv_pct']}% Acc={m['accuracy_pct']}% MCC=+{m['mcc']:.3f}"
        )
        if args.live_api:
            assert not report["api_parity_mismatches"], f"API parity mismatches: {report['api_parity_mismatches']}"
            print("LIVE API PARITY: 24/24 exact verdict & failed_gates match against verqalon.com.")
    assert report["confusion_matrix"]["TP"] == 12 and report["confusion_matrix"]["FN"] == 0
    assert report["confusion_matrix"]["TN"] == 9 and report["confusion_matrix"]["FP"] == 3
    assert report["metrics"]["mcc"] == 0.775
    return 0


if __name__ == "__main__":
    sys.exit(main())
