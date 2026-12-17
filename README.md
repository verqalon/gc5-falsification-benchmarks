# Verqalon GC-5 & GC-5H Computational Falsification Benchmarks (`v1.3.0`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25309148.svg)](https://doi.org/10.5281/zenodo.25309148)
[![Verify Benchmarks](https://github.com/verqalon/gc5-falsification-benchmarks/actions/workflows/verify.yml/badge.svg)](https://github.com/verqalon/gc5-falsification-benchmarks/actions/workflows/verify.yml)

**Publisher:** [Verqalon Research & Engineering](https://verqalon.com) · Operated from The Netherlands (EU)  
**Permanent Zenodo DOI (`v1.1.0` Molecular Archive):** [10.5281/zenodo.25309148](https://doi.org/10.5281/zenodo.25309148)  
**GitHub Repository:** [verqalon/gc5-falsification-benchmarks](https://github.com/verqalon/gc5-falsification-benchmarks)  
**Hugging Face Dataset:** [Verqalon/gc5-falsification-benchmarks](https://huggingface.co/datasets/Verqalon/gc5-falsification-benchmarks)  
**Molecular Technical Whitepaper (PDF, Zenodo `v1.1.0`):** [`paper/Verqalon_GC5_Technical_Whitepaper_v1.1.pdf`](./paper/Verqalon_GC5_Technical_Whitepaper_v1.1.pdf)  
**Pre-Hardware Technical Whitepaper (PDF, `GC-5H v1.0`):** [`paper/Verqalon_GC5H_PreHardware_Whitepaper_v1.0.pdf`](./paper/Verqalon_GC5H_PreHardware_Whitepaper_v1.0.pdf)  
**Official Python SDK:** [verqalon/verqalon-python](https://github.com/verqalon/verqalon-python)

## Overview

This open dataset and standalone reproducible Python suite provide verifiable empirical proof across **702 calibrated physical candidates (`661` eliminated upstream = `94.16%`)** spanning both **Molecular (`GC-5`)** and **Pre-Hardware CNC / Cryogenic (`GC-5H`)** computational falsification:

- **15 Peer-Reviewed Molecular DOI Calibration Cohorts (`benchmarks/gc5_doi_benchmarks.json`):** `512` literature control candidates spanning Gates **G1–G5**, eliminating **`482` dead-end molecules pre-wet-lab (`94.14%` rejection rate)**.
- **12 Deterministic Molecular Controls (`benchmarks/gc5_control_molecules.json`):** `5` verified survivors (including the exact `C18H20N2O3S` para/ortho 3D regioisomer pair `VQ-ISO-PARA-11` / `VQ-ISO-ORTHO-12`) and `7` physical hard-kill controls reproduced by [`scripts/reproduce_gc5_controls.py`](./scripts/reproduce_gc5_controls.py).
- **5 Engineering Standards Pre-Hardware Cohorts (`benchmarks/gc5h_hardware_benchmarks.json` — `HM-01`–`HM-05`):** `190` aerospace/cryogenic hardware designs anchored to Peterson's Stress Concentration Factors (`10.1002/9781119532552`), NIST Cryogenic Material Properties (`10.1007/0-306-47112-4_81`), MMPDS-14 / MIL-HDBK-5J, NASA-STD-5001B, and Chase & Parkinson Tolerance Analysis (`10.1007/BF01580066`), eliminating **`179` designs pre-billet (`94.21%` rejection rate)**.
- **4 Deterministic Pre-Hardware Controls (`benchmarks/gc5h_hardware_controls.json`):** `2` verified survivors (`VQ-HW-CRYO-01` Invar-36 Cryo Flexure, `VQ-HW-AERO-02` Ti-6Al-4V Actuator) and `2` hard-kill controls (`VQ-HW-KILL-CTE-03` Al-6061 on Zerodur CTE mismatch, `VQ-HW-KILL-YIELD-04` thin-web 316L yield/resonance collapse) reproduced standalone by [`scripts/reproduce_gc5h_hardware.py`](./scripts/reproduce_gc5h_hardware.py).
- **External 24-Drug FDA Clinical Holdout Cohort (`benchmarks/fda_clinical_holdout.json`, `data/fda_clinical_holdout.parquet`):** Out-of-sample evaluation of live `GC-5/1.1` (RDKit G1 + 12-conformer `MMFF94s` **310 K Boltzmann ensemble** G2 + hERG/organ safety G3 + stiff `Radau` ODE G4 + 500-draw MC G5) across `12` real FDA-withdrawn/black-box toxicity failures (`Terfenadine`, `Astemizole`, `Cisapride`, `Troglitazone`, `Bromfenac`, `Tolcapone`, `Nefazodone`, `Flutamide`, `Nomifensine`, `Aminoglutethimide`, `Dantrolene`, `Benoxaprofen`) vs. `12` FDA-approved oral & CNS drugs (including `3` transparently retained conservative edge cases: `Lorlatinib`, `Donepezil`, `Ruxolitinib`). Out-of-sample confusion matrix: **`TP = 12, FN = 0, TN = 9, FP = 3`** → **Toxic Kill Sensitivity `100.0%`**, **Approved Specificity `75.0%`**, **Survivor NPV `100.0%`**, **Accuracy `87.5%`**, **Matthews Correlation Coefficient `MCC = +0.775`** — verifiable live via [`scripts/reproduce_fda_holdout.py`](./scripts/reproduce_fda_holdout.py) and [verqalon.com/benchmarks](https://verqalon.com/benchmarks).
- **Zero Blind Vault IP Exposure:** Contains strictly public calibration benchmarks with zero overlap against private Verqalon Blind Vault (`BV-NDA`) assets. All 7 `v1.1.0` Zenodo-archived files remain byte-for-byte immutable (`SHA256SUMS.txt`, 13 verified hashes).

## Pre-Hardware Calibration Figure (`GC-5H`)

![Verqalon GC-5H Cryogenic CTE Drift, Stiff Radau 50 ms Shock Transient, and 500-Draw CNC Stack-Up Yield](./figures/fig4_gc5h_cryo_shock_mc.png)

## Quickstart & Offline Reproduction

```bash
pip install rdkit scipy numpy datasets

git clone https://github.com/verqalon/gc5-falsification-benchmarks.git
cd gc5-falsification-benchmarks

# 1. Verify all 20 calibration cohorts (702 controls, 94.16%) + SHA256SUMS.txt (stdlib only)
python verify_benchmarks.py

# 2. Reproduce 12/12 Molecular GC-5 controls (RDKit + MMFF94s + SciPy Radau + 500x MC)
python scripts/reproduce_gc5_controls.py

# 3. Reproduce 4/4 Pre-Hardware GC-5H controls (Peterson Kt + CTE + 20-DOF FEA + Radau Shock ODE + 500x CNC MC)
python scripts/reproduce_gc5h_hardware.py

# 4. Verify 24-Drug External FDA Clinical Holdout (offline SHA-256 + live verqalon.com API check)
python scripts/reproduce_fda_holdout.py --live
```

## License & Citation

- **Datasets & Technical Whitepaper:** [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/)
- **Reproducible Verification Scripts:** [MIT License](https://opensource.org/licenses/MIT)

```bibtex
@techreport{verqalon2026gc5,
  title       = {Verqalon GC-5: A Deterministic Five-Gate Pre-Synthesis Computational Falsification Architecture and 15-DOI Calibration Suite},
  author      = {{Verqalon Research \& Engineering}},
  institution = {Verqalon},
  year        = {2026},
  month       = {dec},
  version     = {1.1.0},
  doi         = {10.5281/zenodo.25309148},
  url         = {https://doi.org/10.5281/zenodo.25309148}
}
```
