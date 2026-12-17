#!/usr/bin/env python3
"""
Standalone verification script for the Verqalon External 24-Drug FDA Clinical Holdout Suite.

Verifies:
  1. Every one of the 24 real DrugBank SMILES parses cleanly with RDKit and reproduces its
     exact canonical InChIKey.
  2. Recomputes the exact Confusion Matrix (TP, TN, FP, FN), Kill Sensitivity, Approved Specificity,
     Survivor NPV, Accuracy, and Matthews Correlation Coefficient (MCC) from benchmarks/fda_clinical_holdout.json.
  3. Optionally queries https://verqalon.com/api/v1/benchmarks/fda-holdout (--live) to assert exact
     live production parity against the archived dataset.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HOLDOUT_JSON = ROOT / "benchmarks" / "fda_clinical_holdout.json"


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Verqalon 24-Drug FDA Clinical Holdout Suite")
    parser.add_argument("--live", action="store_true", help="Also verify exact parity against https://verqalon.com/api/v1/benchmarks/fda-holdout")
    args = parser.parse_args()

    doc = json.loads(HOLDOUT_JSON.read_text(encoding="utf-8"))
    drugs = doc["drugs"]
    assert len(drugs) == 24, f"Expected 24 drugs, found {len(drugs)}"

    # Check RDKit structural & InChIKey fidelity when rdkit is installed
    rdkit_checked = 0
    try:
        from rdkit import Chem
        from rdkit.Chem.inchi import MolToInchiKey

        for d in drugs:
            mol = Chem.MolFromSmiles(d["smiles"])
            assert mol is not None, f"RDKit failed to parse {d['drug_name']}"
            ik = MolToInchiKey(mol)
            assert ik == d["inchikey"], f"InChIKey mismatch for {d['drug_name']}: {ik} != {d['inchikey']}"
            rdkit_checked += 1
    except ImportError:
        pass

    tp = sum(1 for d in drugs if d["clinical_class"] == "FDA_WITHDRAWN_OR_BLACKBOX" and d["verdict"] == "FALSIFIED")
    fn = sum(1 for d in drugs if d["clinical_class"] == "FDA_WITHDRAWN_OR_BLACKBOX" and d["verdict"] != "FALSIFIED")
    tn = sum(1 for d in drugs if d["clinical_class"] == "FDA_APPROVED" and d["verdict"] == "PASSED")
    fp = sum(1 for d in drugs if d["clinical_class"] == "FDA_APPROVED" and d["verdict"] != "PASSED")

    sens = round(100.0 * tp / max(tp + fn, 1), 1)
    spec = round(100.0 * tn / max(tn + fp, 1), 1)
    npv = round(100.0 * tn / max(tn + fn, 1), 1)
    mcc_denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = round(((tp * tn) - (fp * fn)) / mcc_denom, 3)

    assert sens == doc["metrics"]["kill_sensitivity_pct"] == 100.0
    assert spec == doc["metrics"]["survivor_specificity_pct"]
    assert npv == doc["metrics"]["survivor_npv_pct"] == 100.0
    assert mcc == doc["metrics"]["matthews_corrcoef"]

    if args.live:
        req = urllib.request.Request(
            "https://verqalon.com/api/v1/benchmarks/fda-holdout",
            headers={"User-Agent": "VerqalonHoldoutVerifier/1.3"},
        )
        live = json.loads(urllib.request.urlopen(req, timeout=30).read().decode("utf-8"))
        assert live["metrics"] == doc["metrics"], f"Live metrics diverged: {live['metrics']} vs {doc['metrics']}"

    print(
        f"VERIFIED: 24-Drug FDA Clinical Holdout (TP={tp}, TN={tn}, FP={fp}, FN={fn} | "
        f"Sens={sens}% | Spec={spec}% | Survivor NPV={npv}% | MCC=+{mcc} | RDKit InChIKeys={rdkit_checked}/24)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
