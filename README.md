# Verqalon GC-5 Pre-Synthesis Computational Falsification Benchmarks (`v1.1.0`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25309148.svg)](https://doi.org/10.5281/zenodo.25309148)

**Publisher:** [Verqalon Research & Engineering](https://verqalon.com) Â· Operated from The Netherlands (EU)  
**Permanent Zenodo DOI:** [10.5281/zenodo.25309148](https://doi.org/10.5281/zenodo.25309148)  
**GitHub Repository:** [verqalon/gc5-falsification-benchmarks](https://github.com/verqalon/gc5-falsification-benchmarks)  
**Hugging Face Dataset:** [Verqalon/gc5-falsification-benchmarks](https://huggingface.co/datasets/Verqalon/gc5-falsification-benchmarks)  
**Technical Whitepaper (PDF):** [`paper/Verqalon_GC5_Technical_Whitepaper_v1.1.pdf`](./paper/Verqalon_GC5_Technical_Whitepaper_v1.1.pdf)  
**Official Python SDK:** [verqalon/verqalon-python](https://github.com/verqalon/verqalon-python)  

## Overview

This open dataset and standalone reproducible Python suite provide verifiable empirical proof for the **Verqalon Gate Cascade (`GC-5`)** pre-synthesis computational falsification architecture:

- **15 Peer-Reviewed DOI Calibration Cohorts (`doi_benchmarks`):** `512` literature control candidates spanning Gates **G1â€“G5**, eliminating **`482` dead-end molecules pre-wet-lab (`94.14%` aggregate rejection rate)**.
- **12 Deterministic Public Calibration Controls (`control_molecules`):** `5` verified survivors (`VQ-CTRL-CNS-01`, `VQ-CTRL-ORAL-02`, `VQ-CTRL-PROTAC-03`, and the exact constitutional regioisomer pair `VQ-ISO-PARA-11` / `VQ-ISO-ORTHO-12`, formula `C18H20N2O3S`, identical MW `344.44 Da`, `0.781 kcal/mol` 3D conformer discrimination) and `7` physical hard-kill controls spanning PAINS rhodanine-catechol, unhindered arylamine enone, cationic-amphiphile hERG terfenadine, redox benzoquinone, nitroaromatic, high-TPSA BBB failure, and hyper-flexible conformer strain.
- **100% Standalone Reproducibility (`scripts/reproduce_gc5_controls.py`):** Zero proprietary dependencies â€” runs strictly on `rdkit`, `scipy`, and `numpy` to recompute every G1â€“G5 metric, stiff `Radau` PK/PD & PROTAC ternary hook-effect ODE trajectory, and 500-draw coupled Gaussian Monte Carlo perturbation (`sigma_dG = 0.45 kcal/mol`, `rho = 0.35`).
- **Zero Blind Vault IP Exposure:** Contains strictly public non-proprietary calibration molecules with zero overlap against private Verqalon Blind Vault (`BV-NDA`) assets.

## Gate Cascade (`GC-5`) Summary

| Gate | Physical Method | Hard Falsification Threshold |
|---|---|---|
| **G1** | RDKit 2D sanitization, `PAINS_A/B/C`, `Brenk`, 10-SMARTS CYP panel, Delaney `ESOL`, Wager `CNS-MPO`, Bickerton `QED` | `0` PAINS/Brenk/CYP alerts; `CNS-MPO >= 4.0` & `TPSA <= 95 A^2` (CNS); `QED >= 0.35` (Oral) |
| **G2** | Seeded `ETKDGv3` (`seed=202605`) + `MMFF94s` 3D conformers, Bondi vdW clashes, 3D pharmacophore & `NPR1/NPR2` geometry | `DeltaE_strain <= 5.0 kcal/mol`; `0` steric clashes; Kuntz/Hopkins `LE <= 0.50 kcal/mol/HA` |
| **G3** | Morgan ECFP4 (`r=2, 1024b`) off-target proximity + cationic-amphiphile hERG / platelet / hepatic occupancy | Paralog fold `>= 45x` (CNS) / `30x` (Oral) / `25x` (PROTAC); `hERG <= 15%`; `Platelet <= 12%`; `Hepatic <= 20%` |
| **G4** | 7-state stiff ODE integrated via `scipy.integrate.solve_ivp(method="Radau")` + 24-pt concentration sweep | `IC50/DC50 <= 180 nM` (CNS) / `250 nM`; `Dmax >= 70%`; hook margin `>= 15x`; `t1/2 >= 12 min` |
| **G5** | InChIKey-seeded `N = 500` bivariate Gaussian free-energy perturbation (`sigma = 0.45 kcal/mol`, `rho = 0.35`) | Joint multi-gate Monte Carlo survival `>= 75.0%` (`G1` kills unrescuable = `0.0%`) |

## Quickstart & Offline Verification

```bash
pip install rdkit scipy numpy datasets
```

Load directly with Hugging Face `datasets`:

```python
from datasets import load_dataset

doi_suite = load_dataset("Verqalon/gc5-falsification-benchmarks", "doi_benchmarks", split="train")
controls = load_dataset("Verqalon/gc5-falsification-benchmarks", "control_molecules", split="train")

print(f"DOI Studies: {len(doi_suite)} | Screened: {sum(doi_suite['candidates_screened'])} | Killed: {sum(doi_suite['candidates_killed'])}")
print(controls.to_pandas()[["candidate_name", "modality", "verdict", "le_kcal_mol_ha", "potency_nm", "mc_survival_pct"]])
```

Run the standalone offline RDKit + SciPy `Radau` reproduction script:

```bash
git clone https://github.com/verqalon/gc5-falsification-benchmarks.git
python gc5-falsification-benchmarks/scripts/reproduce_gc5_controls.py
```

Expected output:

```text
VERIFIED: 15/15 DOI benchmarks (482/512 killed = 94.14%) + 12/12 deterministic RDKit+MMFF94s+Radau+MC controls exact match.
```

## License & Citation

- **Dataset & Technical Whitepaper:** [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/)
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

