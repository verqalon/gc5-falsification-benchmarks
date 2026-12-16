# `gc5-falsification-benchmarks` — 15 DOI Pre-Synthesis Falsification Benchmarks (`94.14%` Rejection)

[![Verify Benchmarks](https://github.com/verqalon/gc5-falsification-benchmarks/actions/workflows/verify.yml/badge.svg)](https://github.com/verqalon/gc5-falsification-benchmarks/actions/workflows/verify.yml)
[![Platform](https://img.shields.io/badge/Live_Benchmarks-verqalon.com%2Fbenchmarks-18D2A6)](https://verqalon.com/benchmarks)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Open calibration dataset and audit harness for **[Verqalon Gate Cascade™ (`GC-5`)](https://verqalon.com/benchmarks)** spanning **15 peer-reviewed literature DOI studies** (`512` candidate controls, `482` eliminated upstream of wet-lab synthesis = **`94.14%` pre-synthesis rejection rate**).

## Five-Gate Falsification Matrix

- **`G1` (2D Structural, PAINS/Brenk, CYP & Wager CNS-MPO):** Eliminates pan-assay interference compounds, reactive electrophiles/arylamines, insoluble series (`Delaney ESOL`), and non-penetrant CNS scaffolds (`10.1021/cn100008c`, `10.1021/jm901137j`, `10.1002/cmdc.200700139`, `10.1021/ci034243x`).
- **`G2` (`ETKDGv3` + `MMFF94s` 3D Strain & Kuntz `LE ≤ 0.50 kcal/mol/HA`):** Rejects high-strain bioactive conformers (`ΔE > 5.0 kcal/mol`) and unphysical ligand-efficiency inflation (`10.1073/pnas.96.18.9997`, `10.1021/acs.jcim.5b00654`).
- **`G3` (Paralog Selectivity & Cardiac `hERG` / Platelet / Hepatic Safety):** Enforces homologous isoform discrimination and off-target safety margins.
- **`G4` (Stiff `Radau` PK/PD & PROTAC Ternary Hook-Effect Kinetics):** Integrates implicit Runge-Kutta (`Radau`) 24-hour target engagement and heterobifunctional degrader hook-effect bounds.
- **`G5` (500-Draw Coupled Monte Carlo Perturbation `σ = 0.45 kcal/mol`):** Requires `≥ 75%` multi-gate thermodynamic survival before issuing a **`384`-well `2.5 nL` Beckman Echo (`SD-ECHO`)** transfer deck, **AlphaFold 3** JSON, and **Boltz-2** YAML.

## Reproduce Audit

```bash
python verify_benchmarks.py
```

Explore live interactive controls in **[Gate Cascade™ Studio](https://verqalon.com/studio)** or integrate via **[`verqalon-python`](https://github.com/verqalon/verqalon-python)**.
