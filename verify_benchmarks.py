#!/usr/bin/env python3
"""Deterministic verification harness for Verqalon GC-5 (Molecular) & GC-5H (Pre-Hardware) benchmarks."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path


def main() -> int:
    root = Path(__file__).resolve().parent

    # 1. Verify 15 Molecular DOI Calibration Cohorts (BM-01..BM-15)
    mol_doc = json.loads((root / "benchmarks" / "gc5_doi_benchmarks.json").read_text(encoding="utf-8"))
    studies = mol_doc["benchmarks"]
    assert len(studies) == 15, f"Expected 15 DOI benchmark studies, got {len(studies)}"
    m_screened = sum(int(s["candidates_screened"]) for s in studies)
    m_killed = sum(int(s["candidates_killed"]) for s in studies)
    m_rate = round(100.0 * m_killed / m_screened, 2)
    assert m_screened == 512 and m_killed == 482 and m_rate >= 93.0
    assert {s["primary_gate"] for s in studies} == {"G1", "G2", "G3", "G4", "G5"}
    for s in studies:
        assert s["doi"].startswith("10."), f"Invalid DOI on {s['id']}: {s['doi']}"

    # 2. Verify 5 Pre-Hardware Standards Cohorts (HM-01..HM-05) & 4 Hardware Controls
    hw_doc = json.loads((root / "benchmarks" / "gc5h_hardware_benchmarks.json").read_text(encoding="utf-8"))
    hw_studies = hw_doc["benchmarks"]
    assert len(hw_studies) == 5, f"Expected 5 hardware cohorts, got {len(hw_studies)}"
    h_screened = sum(int(s["candidates_screened"]) for s in hw_studies)
    h_killed = sum(int(s["candidates_killed"]) for s in hw_studies)
    h_rate = round(100.0 * h_killed / h_screened, 2)
    assert h_screened == 190 and h_killed == 179 and h_rate >= 93.0
    assert {s["primary_gate"] for s in hw_studies} == {"H1", "H2", "H3", "H4", "H5"}

    hw_ctrl = json.loads((root / "benchmarks" / "gc5h_hardware_controls.json").read_text(encoding="utf-8"))
    controls = hw_ctrl["controls"]
    assert len(controls) == 4
    assert sum(1 for c in controls if c["reference_output"]["verdict"] == "PASSED") == 2
    assert sum(1 for c in controls if c["reference_output"]["verdict"] == "FALSIFIED") == 2

    # 3. Verify every cryptographic checksum in SHA256SUMS.txt
    sums_lines = [
        ln.strip()
        for ln in (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    for ln in sums_lines:
        expected_hash, rel_path = ln.split(None, 1)
        target = root / rel_path.strip()
        assert target.exists(), f"Missing checksummed file: {rel_path}"
        actual_hash = hashlib.sha256(target.read_bytes()).hexdigest()
        assert actual_hash == expected_hash, f"SHA-256 mismatch on {rel_path}: {actual_hash} != {expected_hash}"

    combined_screened = m_screened + h_screened
    combined_killed = m_killed + h_killed
    combined_rate = round(100.0 * combined_killed / combined_screened, 2)
    print(
        f"VERIFIED: 15 Molecular DOI ({m_killed}/{m_screened} = {m_rate}%) + "
        f"5 Pre-Hardware Standards ({h_killed}/{h_screened} = {h_rate}%) = "
        f"{combined_killed}/{combined_screened} ({combined_rate}%) + {len(sums_lines)} SHA-256 checksums intact."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
