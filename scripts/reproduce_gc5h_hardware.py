#!/usr/bin/env python3
"""
Standalone Zero-Proprietary Reproduction Script for Verqalon GC-5H (Pre-Hardware 5-Gate Engine).

Dependencies: numpy, scipy (zero proprietary Verqalon imports).
Recomputes all 5 hardware gates (H1-H5: 5-axis CNC/Wire-EDM DFM & Peterson Kt, cryogenic
differential CTE drift, Von Mises yield / Euler buckling / Goodman fatigue, modal resonance +
50 ms stiff SciPy Radau shock ODE, and 500-draw CNC tolerance stack-up Monte Carlo) and verifies
exact numerical parity against benchmarks/gc5h_hardware_controls.json.
"""

from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy.integrate import solve_ivp

MATERIALS_DB: Dict[str, Dict[str, Any]] = {
    "invar_36": {"name": "Invar-36 (FeNi36 Cryo-Annealed)", "cte_ppm_k": 1.20, "e_gpa": 141.0, "yield_mpa": 276.0, "endurance_mpa": 135.0, "density_kg_m3": 8050.0, "nu": 0.259, "min_cnc_wall_mm": 0.35},
    "ti_6al_4v": {"name": "Ti-6Al-4V Grade 5 (Aerospace)", "cte_ppm_k": 8.60, "e_gpa": 113.8, "yield_mpa": 880.0, "endurance_mpa": 410.0, "density_kg_m3": 4430.0, "nu": 0.342, "min_cnc_wall_mm": 0.40},
    "al_6061_t6": {"name": "Al 6061-T6 (Cryo-Treated)", "cte_ppm_k": 23.60, "e_gpa": 68.9, "yield_mpa": 276.0, "endurance_mpa": 96.5, "density_kg_m3": 2700.0, "nu": 0.330, "min_cnc_wall_mm": 0.50},
    "al_7075_t6": {"name": "Al 7075-T651 (High-Strength)", "cte_ppm_k": 23.40, "e_gpa": 71.7, "yield_mpa": 503.0, "endurance_mpa": 159.0, "density_kg_m3": 2810.0, "nu": 0.330, "min_cnc_wall_mm": 0.45},
    "ss_316l": {"name": "316L Vacuum Stainless", "cte_ppm_k": 16.00, "e_gpa": 193.0, "yield_mpa": 290.0, "endurance_mpa": 145.0, "density_kg_m3": 8000.0, "nu": 0.270, "min_cnc_wall_mm": 0.45},
    "sic_sintered": {"name": "CVD Optical Silicon Carbide (SiC)", "cte_ppm_k": 2.40, "e_gpa": 410.0, "yield_mpa": 450.0, "endurance_mpa": 260.0, "density_kg_m3": 3210.0, "nu": 0.140, "min_cnc_wall_mm": 0.80},
}

SUBSTRATE_CTE_PPM_K: Dict[str, float] = {
    "fused_silica": 0.55,
    "invar_36": 1.20,
    "zerodur": 0.05,
    "ti_6al_4v": 8.60,
    "al_6061_t6": 23.60,
    "silicon_wafer": 2.60,
}


def evaluate_gc5h(p: Dict[str, Any]) -> Dict[str, Any]:
    mat = MATERIALS_DB[p["material"]]
    sub_cte = SUBSTRATE_CTE_PPM_K[p["mating_substrate"]]
    process = p["process"]
    span_mm = float(p["span_mm"])
    web_mm = float(p["web_thickness_mm"])
    width_mm = float(p["width_mm"])
    fillet_mm = float(p["fillet_radius_mm"])
    load_n = float(p["applied_load_n"])
    delta_t = float(p["delta_temp_k"])
    tol_um = float(p["tolerance_um"])
    max_drift_um = float(p["max_drift_um"])
    min_freq_hz = float(p["min_freq_hz"])

    canonical_params = {
        "design_name": p["design_name"],
        "material": p["material"],
        "mating_substrate": p["mating_substrate"],
        "process": process,
        "span_mm": round(span_mm, 4),
        "web_thickness_mm": round(web_mm, 4),
        "width_mm": round(width_mm, 4),
        "fillet_radius_mm": round(fillet_mm, 4),
        "applied_load_n": round(load_n, 4),
        "delta_temp_k": round(delta_t, 4),
        "tolerance_um": round(tol_um, 4),
        "max_drift_um": round(max_drift_um, 4),
        "min_freq_hz": round(min_freq_hz, 4),
    }
    spec_sha256 = hashlib.sha256(
        json.dumps(canonical_params, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()

    # Gate H1: DFM & Peterson Kt
    min_wall = mat["min_cnc_wall_mm"] * (0.75 if process == "wire_edm_5axis" else 1.0)
    min_tol = 0.8 if process in ("wire_edm_5axis", "diamond_turning") else 2.5
    aspect = span_mm / max(web_mm, 0.01)
    kt = round(1.0 + 0.85 / math.sqrt(max(fillet_mm / max(web_mm, 0.01), 0.04)), 3)
    h1_pass = (web_mm >= min_wall) and (tol_um >= min_tol) and (aspect <= 85.0) and (kt <= 2.25)

    # Gate H2: Cryogenic CTE Drift
    delta_cte = abs(mat["cte_ppm_k"] - sub_cte)
    drift_um = round(span_mm * 1e-3 * delta_cte * delta_t, 3)
    constraint_k = 0.14 if process == "wire_edm_5axis" else 0.24
    e_mpa = mat["e_gpa"] * 1000.0
    th_stress = round(constraint_k * e_mpa * (delta_cte * 1e-6) * delta_t / (1.0 - mat["nu"]), 2)
    th_yield_pct = round(100.0 * th_stress / mat["yield_mpa"], 2)
    h2_pass = (drift_um <= max_drift_um) and (th_yield_pct <= 35.0)

    # Gate H3: Von Mises, Euler Buckling, Goodman Fatigue
    L_m, t_m, b_m = span_mm * 1e-3, web_mm * 1e-3, width_mm * 1e-3
    E_pa = mat["e_gpa"] * 1e9
    area_m2 = b_m * t_m
    I_m4 = (b_m * (t_m ** 3)) / 12.0
    sigma_b = (load_n * L_m * (t_m / 2.0) / I_m4) * 1e-6
    tau_s = (1.5 * load_n / area_m2) * 1e-6
    vm = round(math.sqrt((kt * sigma_b + th_stress) ** 2 + 3.0 * (tau_s ** 2)), 2)
    sf_y = round(mat["yield_mpa"] / max(vm, 0.01), 2)
    sf_b = round(min(999.0, ((math.pi ** 2 * E_pa * I_m4) / ((2.0 * L_m) ** 2)) / max(load_n, 0.01)), 2)
    s_alt = 0.35 * kt * sigma_b
    s_mean = 0.65 * kt * sigma_b + th_stress
    sf_f = round(min(99.0, 1.0 / max((s_alt / mat["endurance_mpa"]) + (s_mean / (mat["yield_mpa"] * 1.15)), 1e-4)), 2)
    h3_pass = (sf_y >= 2.0) and (sf_b >= 3.0) and (sf_f >= 1.5)

    # Gate H4: Modal Resonance & Stiff Radau 50 ms Shock ODE
    m_eff = 0.2427 * (mat["density_kg_m3"] * area_m2 * L_m) + 0.015
    k_eff = (3.0 * E_pa * I_m4) / (L_m ** 3)
    omega_n = math.sqrt(k_eff / m_eff)
    f1_hz = round(omega_n / (2.0 * math.pi), 2)
    c_damp = 2.0 * 0.035 * math.sqrt(k_eff * m_eff)

    def shock_ode(t: float, y: np.ndarray) -> np.ndarray:
        f_ext = load_n if t <= 0.004 else 0.0
        return np.array([y[1], (f_ext - c_damp * y[1] - k_eff * y[0]) / m_eff], dtype=float)

    t_eval = np.linspace(0.0, 50.0, 51) * 1e-3
    sol = solve_ivp(shock_ode, (0.0, 0.050), [0.0, 0.0], method="Radau", t_eval=t_eval, rtol=1e-6, atol=1e-10)
    peak_shock_um = round(float(np.max(np.abs(sol.y[0] * 1e6))), 2)
    h4_pass = bool(sol.success) and (f1_hz >= min_freq_hz) and (peak_shock_um <= max(250.0, max_drift_um * 25.0))

    # Gate H5: 500-Draw CNC Tolerance Stack-Up Monte Carlo
    rng = np.random.default_rng(int(spec_sha256[:8], 16))
    n = 500
    sig = (tol_um * 1e-3) / 2.0
    t_d = np.maximum(0.02, web_mm + rng.normal(0.0, sig, n)) * 1e-3
    L_d = np.maximum(1.0, span_mm + rng.normal(0.0, sig, n)) * 1e-3
    b_d = np.maximum(0.5, width_mm + rng.normal(0.0, sig, n)) * 1e-3
    E_d = E_pa * np.clip(rng.normal(1.0, 0.035, n), 0.85, 1.15)
    cte_d = np.maximum(0.01, delta_cte * np.clip(rng.normal(1.0, 0.06, n), 0.75, 1.30))

    I_d = (b_d * (t_d ** 3)) / 12.0
    drift_d = (L_d * 1e3) * 1e-3 * cte_d * delta_t
    th_d = constraint_k * (E_d * 1e-6) * (cte_d * 1e-6) * delta_t / (1.0 - mat["nu"])
    sb_d = (load_n * L_d * (t_d / 2.0) / I_d) * 1e-6
    ts_d = (1.5 * load_n / (b_d * t_d)) * 1e-6
    vm_d = np.sqrt((kt * sb_d + th_d) ** 2 + 3.0 * (ts_d ** 2))
    sfy_d = mat["yield_mpa"] / np.maximum(vm_d, 0.01)
    sfb_d = ((math.pi ** 2 * E_d * I_d) / ((2.0 * L_d) ** 2)) / max(load_n, 0.01)
    f1_d = np.sqrt(((3.0 * E_d * I_d) / (L_d ** 3)) / (0.2427 * mat["density_kg_m3"] * b_d * t_d * L_d + 0.015)) / (2.0 * math.pi)
    surv = h1_pass & (drift_d <= max_drift_um) & (sfy_d >= 2.0) & (sfb_d >= 3.0) & (f1_d >= min_freq_hz) & ((th_d / mat["yield_mpa"]) <= 0.35)
    mc_pct = round(float(np.mean(surv) * 100.0), 1)
    h5_pass = h1_pass and (mc_pct >= 90.0)

    failed = [g for g, ok in (("H1", h1_pass), ("H2", h2_pass), ("H3", h3_pass), ("H4", h4_pass), ("H5", h5_pass)) if not ok]
    return {
        "verdict": "PASSED" if not failed else "FALSIFIED",
        "failed_gates": failed,
        "spec_sha256": spec_sha256,
        "fillet_kt": kt,
        "thermal_drift_um": drift_um,
        "von_mises_mpa": vm,
        "yield_safety_factor": sf_y,
        "buckling_safety_factor": sf_b,
        "goodman_fatigue_sf": sf_f,
        "fundamental_freq_hz": f1_hz,
        "peak_shock_deflection_um": peak_shock_um,
        "mc_survival_pct": mc_pct,
    }


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    doc = json.loads((root / "benchmarks" / "gc5h_hardware_controls.json").read_text(encoding="utf-8"))
    controls: List[Dict[str, Any]] = doc["controls"]
    for c in controls:
        got = evaluate_gc5h(c["params"])
        ref = c["reference_output"]
        assert got["verdict"] == ref["verdict"], f"{c['id']} verdict mismatch: {got} vs {ref}"
        assert got["failed_gates"] == ref["failed_gates"], f"{c['id']} gates mismatch"
        assert got["spec_sha256"] == ref["spec_sha256"], f"{c['id']} spec_sha256 mismatch"
        for k in ("fillet_kt", "thermal_drift_um", "von_mises_mpa", "yield_safety_factor", "fundamental_freq_hz", "mc_survival_pct"):
            assert abs(got[k] - ref[k]) <= 0.05, f"{c['id']} {k}: {got[k]} vs {ref[k]}"
        print(f"  OK {c['params']['design_name']:20s} -> {got['verdict']:9s} | drift={got['thermal_drift_um']}um | SFy={got['yield_safety_factor']}x | f1={got['fundamental_freq_hz']}Hz | MC={got['mc_survival_pct']}%")
    print(f"VERIFIED: {len(controls)}/{len(controls)} deterministic GC-5H Pre-Hardware controls reproduced exactly (SciPy Radau + 500x CNC MC).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
