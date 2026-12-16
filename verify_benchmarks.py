#!/usr/bin/env python3
"""Deterministic verification harness for Verqalon GC-5 DOI calibration benchmarks."""

from __future__ import annotations

import json
import sys
from pathlib import Path


def main() -> int:
    data_path = Path(__file__).resolve().parent / "benchmarks" / "gc5_doi_benchmarks.json"
    doc = json.loads(data_path.read_text(encoding="utf-8"))
    studies = doc["benchmarks"]

    assert len(studies) == 15, f"Expected 15 DOI benchmark studies, got {len(studies)}"
    screened = sum(int(s["candidates_screened"]) for s in studies)
    killed = sum(int(s["candidates_killed"]) for s in studies)
    rate = round(100.0 * killed / screened, 2)

    assert screened == 512, f"Expected 512 total candidates screened, got {screened}"
    assert killed == 482, f"Expected 482 pre-wet-lab killed candidates, got {killed}"
    assert rate >= 93.0, f"Expected >= 93.0% pre-synthesis rejection rate, got {rate}%"

    gates_covered = {s["primary_gate"] for s in studies}
    assert gates_covered == {"G1", "G2", "G3", "G4", "G5"}, f"Missing gate coverage: {gates_covered}"

    for s in studies:
        assert s["doi"].startswith("10."), f"Invalid DOI on {s['id']}: {s['doi']}"
        assert 0 < int(s["candidates_killed"]) <= int(s["candidates_screened"])

    print(f"VERIFIED: 15/15 DOI benchmarks | {killed}/{screened} killed pre-synthesis ({rate}%) across G1-G5.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
