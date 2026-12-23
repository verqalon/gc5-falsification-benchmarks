# Verqalon Open-Science Benchmark: Computational Falsification of Brain-Penetrant MTA-Cooperative PRMT5 Inhibitors for `MTAP`-Deleted Glioblastoma

**Release ID:** `VERQALON-GBM-PRMT5-BENCHMARK-v1`  
**License:** `CC-BY-4.0` (Benchmark Datasets, Ledger, Echo Assay Template) / `MIT` (Methodology)  
**Platform & Blind Vault (`BV-NDA`):** [https://verqalon.com/#vault](https://verqalon.com/#vault)  
**Ledger `KL-SHA256`:** `64344cd6006b0e50fa1795c76e8cd4db87ffc9c553fee58075dbcf761583515f`

---

## Why We Are Releasing This Benchmark Openly

Roughly **45–50% of adult IDH-wildtype Glioblastoma (`GBM`, `MONDO_0018177`)** harbors homozygous `MTAP` deletion, accumulating intracellular `MTA` and creating a validated synthetic-lethal vulnerability to **MTA-cooperative `PRMT5` inhibition** (`ENSG00000100462`). Yet clinical translation into GBM has stalled: **Tango Therapeutics terminated `TNG908` (`NCT05275478`, Nov 2024) with `0/23` partial responses in GBM** after high polar surface area (`TPSA = 101.2 Å²`) limited human CSF/plasma penetration (`~30%`) and forced dose-limiting CNS/AST/CK toxicities (`900 mg BID`). Meanwhile, peripheral leaders `AMG 193` (`TPSA = 90.6 Å²`), `TNG462` (`104.5 Å²`), and `MRTX1719` (`122.6 Å²`) remain efflux-limited across the human blood-brain barrier.

Rather than publishing cherry-picked *in silico* scores, Verqalon is releasing our **complete 3-round adversarial falsification benchmark (`PDB 9ZL3` `1.71 Å` vs. `PDB 7L1G` `2.47 Å`)**—documenting both our validated clinical control baselines AND **five real computational traps our own independent Hostile Red-Team Critics caught and killed before spending a single dollar on wet-lab synthesis**.

---

## 1. Validated Clinical & Crystallographic Control Benchmark (`PDB 9ZL3` vs. `7L1G`)

All public reference structures were evaluated through an identical **symmetric pH 7.4 OpenMM `amber14-all` + `PDBFixer` receptor preparation** (`9ZL3` + `MTA` vs. isogenic `9ZL3` + `SAM` vs. holo `7L1G` + `SAM`, aligned at `0.530 Å` pocket RMSD), **multi-conformer chair-selected `15 × 15 × 15 Å` protonated `[nH+]` AutoDock Vina v1.2.7 docking** (validating native `(1R)` **`A1C37` redocking at `0.383 Å` heavy-atom RMSD**), pocket-aware MMFF94s relaxation, strict directional `D–H···A` (`≤ 3.40 Å`, `H···A ≤ 2.60 Å`, `∠ ≥ 120°`) + electrostatic lone-pair clash auditing (`≤ 3.50 Å`), and **chair-anchored, zero-inflation 500-draw Monte Carlo PK/PD** (`0` ad hoc SAM shift, `1×` uninflated SAM `IC50`).

| Clinical / Crystal Benchmark | Clinical Status in GBM | MW / cLogP | TPSA (`Å²`) | CNS-MPO | `ΔG_MTA` (`15 Å`) | `ΔΔG_sw` / `ΔΔG_7L1G` | Chair Strain (`kcal/mol`) | Conservative `Kp,uu` | Zero-Infl `7L1G` GBM SDMA | Uninflated `1×` Marrow Occ | 500× MC Survival |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`AMG 193`** *(Chair Anchor)* | Active Ph1/2 (Peripheral; low BBB) | `444.4 / 3.47` | `90.57` | `4.41` | `-11.35` | `-1.65 / -3.41` | `1.30` | `0.150` | `72.8%` | `13.0%` | **`23.4%`** |
| **`TNG908`** | **Terminated Nov 2024 (`0/23` GBM PRs)** | `409.5 / 3.52` | `101.21` | `4.00` | `-9.93` | `-0.95 / -2.01` | `26.27` | `0.086` | `0.0%` | `0.0%` | **`0.0%`** |
| **`A1C37` (`9ZL3` Native)** | Crystal Anchor (`0.383 Å` redock) | `424.4 / 2.86` | `117.00` | `3.71` | `-10.59` | `-1.07 / -2.11` | `5.01` | `0.040` | `0.1%` | `0.2%` | **`0.0%`** |
| **`MRTX1719`** | Peripheral Ph1/2 (`BMS-986504`) | `434.4 / 4.21` | `122.61` | `2.77` | `-9.64` | `+0.27 / -2.00` | `4.78` | `0.040` | `0.0%` | `0.0%` | **`0.0%`** |
| **`TNG462`** | Peripheral Ph1/2 (Non-CNS) | `417.4 / 3.90` | `104.45` | `2.24` | `-8.06` | `+1.26 / -0.82` | `22.76` | `0.040` | `0.0%` | `0.0%` | **`0.0%`** |
| **`VQ-GBM-701`** *(Blind Vault)* | Pre-Synthesis Co-Dev (`BV-NDA`) | `351.5 / 3.09` | **`68.45`** | **`5.41`** | `-11.22` | `-1.11 / -3.11` | **`0.47`** | **`0.307`** | **`77.8%`** | **`13.5%`** | **`29.8%`** |

![Gen-2.5 Non-Disclosing OpenMM MD Stability and Chair-Anchored Zero-Inflation Therapeutic Window](gen25_nondisclosing_md_and_unbiased_pkpd.png)

---

## 2. Five Real *In Silico* Falsification Traps Caught Before Synthesis (Open Lessons for the Field)

Across `77` novel designs audited by **three independent Hostile Red-Team Critics**, our falsification cascade uncovered five subtle failure modes that routinely produce false positives in AI drug discovery pipelines:

1. **Unprotonated `22 Å` Docking Flip Artifact (`Round 1`):** Docking neutral `2-aminopyridine` warheads in a `22 Å` box let ligands flip `180°` and place lone pairs directly against acidic `Glu444.OE2-`. Switching to a `15 Å` catalytic box with active-site protonated `[nH+]` warheads locked native `(1R)` `A1C37` at `0.383 Å` RMSD and restored canonical bidentate `Glu444`/`Glu435` + `Phe580.N` + `Lys333.NZ+` geometry on `AMG 193`.
2. **`35.5×` Cheng–Prusoff Selectivity Double-Counting (`Round 1`):** Applying a `7×` Cheng–Prusoff SAM multiplier on top of direct `PRMT5·SAM` docking `ΔG` (plus a `+1.0 kcal/mol` bonus) artificially inflated healthy marrow safety by `35.5×`. Removing both reduced Round-1 leads from `>90%` to `0.4–3.0%` MC survival and exposed true narrow-window selectivity.
3. **Single-Conformer Twist-Boat Strain-Anchor Bias (`Gen-2` → `Gen-2.5`):** Single-conformer Meeko/Vina input embedded `AMG 193`'s morpholine in a twist-boat (`11.39 kcal/mol` strain), shifting calibration by `+1.59` to `+2.32 kcal/mol` (`13×–43×` phantom potency bonus for low-strain designs). Multi-conformer chair selection cut `AMG 193` strain to `1.30 kcal/mol` (and our Critic #3 further proved `100`-conformer sampling is required over `16` conformers to eliminate residual `2–3 kcal/mol` rotamer under-sampling).
4. **Angle-Blind MD H-Bond Occupancy & Thermodynamic `pKa` Double-Standard (`Gen-2` → `Gen-2.5`):** Distance-only MD trackers miscounted monodentate `Glu444` contacts as bidentate and missed broken `105°` `Glu435` angles. Likewise, depressing ring `pKa` below `6.0` with strong EWGs boosts predicted blood neutrality (`Kp,uu`) while incurring an unmodeled `+0.9` to `+3.8 kcal/mol` thermodynamic protonation penalty (`ΔΔG_prot`) inside the `Glu444` pocket.
5. **Why `ECFP4 < 0.25` + `0 PubChem CIDs` Is NEVER Patent FTO (`Gen-2` & `Gen-2.5`):** Live claim-level patent audits caught that `0 PubChem CIDs` and low 2D Tanimoto still collided with **Amgen `WO2022115377A1` / `WO2022132914A1`** (tricyclic series) and **Beijing Tide `WO2025098450A1` Claim 1 & 11** (bicyclic `3-haloalkyl` `2-aminoquinoline-6-carboxamides`) — halting synthesis BEFORE spending `\$15k+` on unpatentable chemistry!

---

## 3. Included Open-Science Files (Zero Proprietary Structures Disclosed)

- `clinical_controls_benchmark.csv` — Complete chair-anchored `15 Å` docking, OpenMM `50 ps` MD (`AMG 193`), and zero-inflation PK/PD metrics for all public clinical & crystal benchmarks.
- `open_science_echo384_prmt5_mta_template.csv` — Ready-to-run **384-well (`A01–P24`) `2.5 nL`-quantized Beckman Echo acoustic dispense plate** (`≤ 0.50% v/v` DMSO, outer PBS moat, `PRMT5:MEP50 + 25 µM MTA` primary + `+ 25 µM SAM` selectivity + `hERG`/`TLR8` (`R848` ctrl)/`HepG2` safety panel) for any academic or consortium lab testing `PRMT5·MTA` candidates.
- `nondisclosing_kl_sha256_benchmark_ledger.json` — Cryptographically hashed `KL-SHA256` falsification benchmark ledger.
- `gen25_nondisclosing_md_and_unbiased_pkpd.png` — 300-DPI non-disclosing OpenMM MD stability and chair-anchored zero-inflation PK/PD comparison chart.

**Pharmaceutical BD & Co-Development:** Full encrypted multi-generation structures, `50 ps` OpenMM MD PDB trajectories, 3 independent Hostile Red-Team forensic reports, and CAS-verified 5-step CRO synthesis packages for **`VQ-GBM-701`** are held exclusively inside the Verqalon Blind Vault under mutual `BV-NDA` at [https://verqalon.com/#vault](https://verqalon.com/#vault).

---

### Attributions
Open Targets Platform (`MONDO_0018177`, `ENSG00000100462`), ClinicalTrials.gov (`NCT05275478`, `NCT05094336`, `NCT05732831`, `NCT05245500`), RCSB PDB (`9ZL3`, `7L1G`), ChEMBL, PubChem, RDKit, OpenMM + PDBFixer, OpenFF 2.2.0 Sage, Meeko, AutoDock Vina v1.2.7, SciPy. *All results are pre-clinical in silico benchmarks and do not represent clinically proven therapies.*
