"""
V5 Calibration Verification on Already-Quarantined Development Cohorts ONLY
===========================================================================
Checks v5 mechanistic calibration STRICTLY on previously unblinded, permanently
quarantined Cohort A (LITHE, RA-BEAM, AIM, DESIRABLE Q6M & Q3M, IMAGE) and
retrospective diagnostics on quarantined Cohort B (DE019, C-EARLY, AGREE).
ZERO access to any untouched v5 holdout trial!
"""

import os
import sys
import numpy as np
import pandas as pd

V5_DIR = r"E:\workFolder6\research6_first_principles_ra\v5_mechanistic_validation"
sys.path.insert(0, V5_DIR)
from v5_mechanistic_pkpd_qsp import DrugPKPD, simulate_virtual_cohort

PLACEBO = DrugPKPD(
    name="Placebo + MTX", route="placebo", dose_mg=0.0, mw_g_mol=454.0,
    interval_days=7.0, F_bioavail=1.0, ka_per_day=1.0, Vd_L=40.0,
    t_half_days=1.0, fu_plasma=1.0, Kd_nM=10.0,
)

# Class-level mechanistic PD constants (identical for every drug within a target class!)
CLASS_PD = {
    "anti_IL6R": dict(eta_auto_P=0.25, eta_syn_I=0.46, eta_oc_diff=0.34),
    "anti_TNF":  dict(eta_auto_P=0.24, eta_syn_I=0.42, eta_oc_diff=0.48),
    "JAKi":      dict(eta_auto_P=0.20, eta_syn_I=0.40, eta_oc_diff=0.32),
    "CTLA4_Ig":  dict(eta_auto_P=0.36, eta_syn_I=0.16, eta_oc_diff=0.08),
    "anti_CD20": dict(eta_auto_P=0.42, delta_plasma_kill=0.12, eta_syn_I=0.16, eta_oc_diff=0.16),
    "anti_RANKL": dict(eta_oc_diff=0.90),
}

# Cohort A: Original 5 calibration trials (+ DESIRABLE Q3M dose-interval check!)
COHORT_A = [
    ("LITHE (TCZ 8mg/kg Q4W, W52)", DrugPKPD(
        name="Tocilizumab 8mg/kg IV Q4W", route="systemic", dose_mg=560.0, mw_g_mol=148000.0,
        interval_days=28.0, F_bioavail=1.0, ka_per_day=60.0, Vd_L=6.4, t_half_days=13.0,
        fu_plasma=1.0, Kd_nM=2.5, **CLASS_PD["anti_IL6R"],
    ), 365.0, 6.5, "mtx_ir", "ESR", 58.5, 76.1, 71.4, 48.0),
    ("RA-BEAM (BARI 4mg QD, W24)", DrugPKPD(
        name="Baricitinib 4mg PO QD", route="systemic", dose_mg=4.0, mw_g_mol=371.4,
        interval_days=1.0, F_bioavail=0.79, ka_per_day=8.0, Vd_L=76.0, t_half_days=0.50,
        fu_plasma=0.50, Kd_nM=5.9, **CLASS_PD["JAKi"],
    ), 168.0, 5.8, "mtx_ir", "CRP", 39.1, 67.9, 63.0, 34.0),
    ("AIM (ABA 10mg/kg Q4W, W52)", DrugPKPD(
        name="Abatacept 750mg IV Q4W", route="systemic", dose_mg=750.0, mw_g_mol=92000.0,
        interval_days=28.0, F_bioavail=1.0, ka_per_day=60.0, Vd_L=6.3, t_half_days=13.1,
        fu_plasma=1.0, Kd_nM=4.0, **CLASS_PD["CTLA4_Ig"],
    ), 365.0, 6.4, "mtx_ir", "CRP", 42.0, 44.7, 50.8, 23.8),
    ("DESIRABLE Q6M (DMAB 60mg, W52)", DrugPKPD(
        name="Denosumab 60mg SC Q6M", route="systemic", dose_mg=60.0, mw_g_mol=147000.0,
        interval_days=180.0, F_bioavail=0.62, ka_per_day=0.25, Vd_L=5.2, t_half_days=25.4,
        fu_plasma=1.0, Kd_nM=0.28, **CLASS_PD["anti_RANKL"],
    ), 365.0, 5.6, "mtx_ir", "CRP", 14.0, 48.0, 5.9, 5.0),
    ("DESIRABLE Q3M (DMAB 60mg, W52)", DrugPKPD(
        name="Denosumab 60mg SC Q3M", route="systemic", dose_mg=60.0, mw_g_mol=147000.0,
        interval_days=90.0, F_bioavail=0.62, ka_per_day=0.25, Vd_L=5.2, t_half_days=25.4,
        fu_plasma=1.0, Kd_nM=0.28, **CLASS_PD["anti_RANKL"],
    ), 365.0, 5.6, "mtx_ir", "CRP", 14.0, 77.6, 5.9, 5.0),
    ("IMAGE (RTX 2x1000mg, W52)", DrugPKPD(
        name="Rituximab 2x1000mg IV Q24W", route="systemic", dose_mg=1000.0, mw_g_mol=145000.0,
        interval_days=168.0, custom_dose_days=(0.0, 14.0, 168.0, 182.0),
        F_bioavail=1.0, ka_per_day=60.0, Vd_L=4.5, t_half_days=21.0,
        fu_plasma=1.0, Kd_nM=5.0, **CLASS_PD["anti_CD20"],
    ), 365.0, 6.8, "mtx_naive", "ESR", 49.4, 68.4, 63.0, 30.5),
]

# Retrospective diagnostic on already-quarantined Cohort B (NOT holdout — purely diagnostic!)
RETRO_B = [
    ("DE019 [RETRO] (ADA 40mg Q2W, W52)", DrugPKPD(
        name="Adalimumab 40mg SC Q2W", route="systemic", dose_mg=40.0, mw_g_mol=148000.0,
        interval_days=14.0, F_bioavail=0.64, ka_per_day=0.28, Vd_L=5.5, t_half_days=14.0,
        fu_plasma=1.0, Kd_nM=0.10, **CLASS_PD["anti_TNF"],
    ), 365.0, 6.3, "mtx_ir", "CRP", 44.0, 100.0, 90.0, 23.0),
    ("C-EARLY [RETRO] (CZP 200mg Q2W, W52)", DrugPKPD(
        name="Certolizumab Pegol 200mg SC Q2W", route="systemic", dose_mg=200.0, mw_g_mol=91000.0,
        interval_days=14.0, F_bioavail=0.80, ka_per_day=0.30, Vd_L=7.0, t_half_days=14.0,
        fu_plasma=1.0, Kd_nM=0.09, **CLASS_PD["anti_TNF"],
    ), 365.0, 6.7, "mtx_naive", "ESR", 54.0, 90.9, 85.7, 42.6),
    ("AGREE [RETRO] (ABA 10mg/kg Q4W, M12)", DrugPKPD(
        name="Abatacept 750mg IV Q4W", route="systemic", dose_mg=750.0, mw_g_mol=92000.0,
        interval_days=28.0, F_bioavail=1.0, ka_per_day=60.0, Vd_L=6.3, t_half_days=13.1,
        fu_plasma=1.0, Kd_nM=4.0, **CLASS_PD["CTLA4_Ig"],
    ), 365.0, 6.3, "mtx_naive", "CRP", 51.1, 43.8, 23.5, 41.4),
]

def run_set(title, items):
    rows = []
    for idx, (label, drug, days, bl_das, pop, scale, oi, oe, oj, orem) in enumerate(items):
        pbo = simulate_virtual_cohort(PLACEBO, n_patients=200, t_end_days=days, baseline_das28_mean=bl_das, trial_population=pop, das28_scale=scale, seed=100 + idx)
        act = simulate_virtual_cohort(drug, n_patients=200, t_end_days=days, baseline_das28_mean=bl_das, trial_population=pop, das28_scale=scale, seed=100 + idx)
        pe = (1.0 - act["mean_erosion_delta"] / pbo["mean_erosion_delta"]) * 100.0
        pj = (1.0 - act["mean_jsn_delta"] / pbo["mean_jsn_delta"]) * 100.0
        pi = act["mean_das28_pct_drop"]
        prem = act["das28_remission_lt26_pct"]
        rows.append({
            "trial": label, "pbo_rem": pbo["das28_remission_lt26_pct"],
            "p_inf": round(pi, 1), "o_inf": oi, "e_inf": round(pi - oi, 1),
            "p_ero": round(pe, 1), "o_ero": oe, "e_ero": round(pe - oe, 1),
            "p_jsn": round(pj, 1), "o_jsn": oj, "e_jsn": round(pj - oj, 1),
            "p_rem": round(prem, 1), "o_rem": orem, "e_rem": round(prem - orem, 1),
        })
    df = pd.DataFrame(rows)
    print(f"\n=== {title} ===")
    print(df.to_string(index=False))
    print(f"MAE: Inflam={df['e_inf'].abs().mean():.1f}% | Erosion={df['e_ero'].abs().mean():.1f}% | JSN={df['e_jsn'].abs().mean():.1f}% | Remission={df['e_rem'].abs().mean():.1f}%")

run_set("V5 CALIBRATION — QUARANTINED COHORT A (ZERO HOLDOUT ACCESS)", COHORT_A)
run_set("V5 RETROSPECTIVE DIAGNOSTIC — QUARANTINED COHORT B (NOT HOLDOUT!)", RETRO_B)
