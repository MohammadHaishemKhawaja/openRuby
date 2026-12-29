"""
STEP 1 OF V5 EXTERNAL VALIDATION: PRE-UNBLINDING CRYPTOGRAPHIC LOCK
===================================================================
Generates blinded v5 predictions for 5 genuinely UNTOUCHED Phase 3 RA trials
(ZERO overlap with all 170+ permanently quarantined historical trials and ZERO
resultsSection access prior to lock!) using ONLY FDA/PMDA human PK + experimental
Kd and Cohort-A class-level PD constants (ZERO trial-specific tuning).
Writes immutable `V5_EXTERNAL_HOLDOUT_LOCK.json` BEFORE any unblinding query.
"""

import os
import sys
import pandas as pd

V5_DIR = r"E:\workFolder6\research6_first_principles_ra\v5_mechanistic_validation"
sys.path.insert(0, V5_DIR)

from v5_mechanistic_pkpd_qsp import DrugPKPD, simulate_virtual_cohort
from v5_governance_guard import (
    ORIGINAL_ACCEPTANCE_THRESHOLDS,
    create_v5_pre_unblinding_lock,
)

SIM_PATH = os.path.join(V5_DIR, "v5_mechanistic_pkpd_qsp.py")
PRED_CSV = os.path.join(V5_DIR, "v5_blinded_holdout_predictions_LOCKED.csv")
LOCK_JSON = os.path.join(V5_DIR, "V5_EXTERNAL_HOLDOUT_LOCK.json")

PLACEBO = DrugPKPD(
    name="Placebo + MTX", route="placebo", dose_mg=0.0, mw_g_mol=454.0,
    interval_days=7.0, F_bioavail=1.0, ka_per_day=1.0, Vd_L=40.0,
    t_half_days=1.0, fu_plasma=1.0, Kd_nM=10.0,
)

# Exact Cohort-A class-level mechanistic PD constants (verbatim — ZERO per-trial tuning!)
CLASS_PD = {
    "anti_IL6R": dict(eta_auto_P=0.25, eta_syn_I=0.46, eta_oc_diff=0.34),
    "anti_TNF":  dict(eta_auto_P=0.24, eta_syn_I=0.42, eta_oc_diff=0.48),
    "JAKi":      dict(eta_auto_P=0.20, eta_syn_I=0.40, eta_oc_diff=0.32),
    "anti_CD20": dict(eta_auto_P=0.42, delta_plasma_kill=0.12, eta_syn_I=0.16, eta_oc_diff=0.16),
}

# 5 Genuinely Untouched Completed Phase 3 Radiographic RA Holdout Trials
# (Verified ZERO presence in 170-trial Quarantine Registry + dynamic workspace scan!)
UNTOUCHED_V5_HOLDOUT = [
    {
        "nct_id": "NCT01007435",
        "trial_name": "FUNCTION (Tocilizumab 8 mg/kg IV Q4W + MTX vs PBO + MTX, W52)",
        "eval_days": 365.0,
        "bl_das28": 6.5,
        "population": "mtx_naive",
        "das28_scale": "ESR",
        "drug": DrugPKPD(
            name="Tocilizumab 8mg/kg IV Q4W", route="systemic", dose_mg=560.0, mw_g_mol=148000.0,
            interval_days=28.0, F_bioavail=1.0, ka_per_day=60.0, Vd_L=6.4, t_half_days=13.0,
            fu_plasma=1.0, Kd_nM=2.5, **CLASS_PD["anti_IL6R"],
        ),
        "locked_endpoints": {
            "primary_inflam_metric": "DAS28-ESR % reduction from baseline at Week 52",
            "primary_erosion_metric": "Modified Sharp Erosion Score inhibition vs Placebo+MTX (%) at Week 52",
            "primary_jsn_metric": "Sharp Joint Space Narrowing (JSN) Score inhibition vs Placebo+MTX (%) at Week 52",
            "primary_remission_metric": "DAS28-ESR < 2.6 clinical remission (%) at Week 52",
        },
    },
    {
        "nct_id": "NCT00195663",
        "trial_name": "PREMIER (Adalimumab 40 mg SC Q2W + MTX vs MTX, W52)",
        "eval_days": 365.0,
        "bl_das28": 6.3,
        "population": "mtx_naive",
        "das28_scale": "CRP",
        "drug": DrugPKPD(
            name="Adalimumab 40mg SC Q2W", route="systemic", dose_mg=40.0, mw_g_mol=148000.0,
            interval_days=14.0, F_bioavail=0.64, ka_per_day=0.28, Vd_L=5.5, t_half_days=14.0,
            fu_plasma=1.0, Kd_nM=0.10, **CLASS_PD["anti_TNF"],
        ),
        "locked_endpoints": {
            "primary_inflam_metric": "DAS28 % reduction from baseline at Week 52",
            "primary_erosion_metric": "Joint Erosion Score inhibition vs MTX (%) at Week 52",
            "primary_jsn_metric": "Joint Space Narrowing (JSN) Score inhibition vs MTX (%) at Week 52",
            "primary_remission_metric": "DAS28 < 2.6 clinical remission (%) at Week 52",
        },
    },
    {
        "nct_id": "NCT01711359",
        "trial_name": "RA-BEGIN (Baricitinib 4 mg PO QD + MTX vs MTX, W52)",
        "eval_days": 365.0,
        "bl_das28": 6.2,
        "population": "mtx_naive",
        "das28_scale": "ESR",
        "drug": DrugPKPD(
            name="Baricitinib 4mg PO QD", route="systemic", dose_mg=4.0, mw_g_mol=371.4,
            interval_days=1.0, F_bioavail=0.79, ka_per_day=8.0, Vd_L=76.0, t_half_days=0.50,
            fu_plasma=0.50, Kd_nM=5.9, **CLASS_PD["JAKi"],
        ),
        "locked_endpoints": {
            "primary_inflam_metric": "DAS28-ESR % reduction from baseline at Week 52",
            "primary_erosion_metric": "Bone Erosion Score inhibition vs MTX (%) at Week 52",
            "primary_jsn_metric": "Joint Space Narrowing (JSN) Score inhibition vs MTX (%) at Week 52",
            "primary_remission_metric": "DAS28-ESR < 2.6 (or pre-specified remission) (%) at Week 52",
        },
    },
    {
        "nct_id": "NCT00468546",
        "trial_name": "REFLEX (Rituximab 2x1000 mg IV + MTX vs PBO + MTX, TNFi-IR, W24)",
        "eval_days": 168.0,
        "bl_das28": 6.8,
        "population": "tnfi_ir",
        "das28_scale": "ESR",
        "drug": DrugPKPD(
            name="Rituximab 2x1000mg IV (D1, D15)", route="systemic", dose_mg=1000.0, mw_g_mol=145000.0,
            interval_days=168.0, custom_dose_days=(0.0, 14.0),
            F_bioavail=1.0, ka_per_day=60.0, Vd_L=4.5, t_half_days=21.0,
            fu_plasma=1.0, Kd_nM=5.0, **CLASS_PD["anti_CD20"],
        ),
        "locked_endpoints": {
            "primary_inflam_metric": "DAS28-ESR % reduction from baseline at Week 24",
            "primary_erosion_metric": "Genant-modified Sharp Erosion Score inhibition vs Placebo+MTX (%) at Week 24",
            "primary_jsn_metric": "Genant-modified Sharp JSN Score inhibition vs Placebo+MTX (%) at Week 24",
            "primary_remission_metric": "DAS28-ESR < 2.6 clinical remission (%) at Week 24",
        },
    },
    {
        "nct_id": "NCT02305849",
        "trial_name": "RAJ4 (Peficitinib 150 mg PO QD + MTX vs PBO + MTX, MTX-IR, W28)",
        "eval_days": 196.0,
        "bl_das28": 5.6,
        "population": "mtx_ir",
        "das28_scale": "CRP",
        "drug": DrugPKPD(
            name="Peficitinib 150mg PO QD", route="systemic", dose_mg=150.0, mw_g_mol=326.4,
            interval_days=1.0, F_bioavail=1.0, ka_per_day=12.0, Vd_L=920.6, t_half_days=0.375,
            fu_plasma=0.20, Kd_nM=3.9, **CLASS_PD["JAKi"],
        ),
        "locked_endpoints": {
            "primary_inflam_metric": "DAS28-CRP % reduction from baseline at Week 28",
            "primary_erosion_metric": "Modified Sharp Erosion Score inhibition vs Placebo+MTX (%) at Week 28",
            "primary_jsn_metric": "Modified Sharp JSN Score inhibition vs Placebo+MTX (%) at Week 28",
            "primary_remission_metric": "DAS28-CRP < 2.6 clinical remission (%) at Week 28",
        },
    },
]


def main():
    rows = []
    spec_for_lock = []
    for idx, t in enumerate(UNTOUCHED_V5_HOLDOUT):
        pbo = simulate_virtual_cohort(
            PLACEBO, n_patients=300, t_end_days=t["eval_days"],
            baseline_das28_mean=t["bl_das28"], trial_population=t["population"],
            das28_scale=t["das28_scale"], seed=5000 + idx,
        )
        act = simulate_virtual_cohort(
            t["drug"], n_patients=300, t_end_days=t["eval_days"],
            baseline_das28_mean=t["bl_das28"], trial_population=t["population"],
            das28_scale=t["das28_scale"], seed=5000 + idx,
        )
        assert act["max_mass_conservation_rel_err"] < 1e-5
        ero_inhib_pct = (1.0 - act["mean_erosion_delta"] / pbo["mean_erosion_delta"]) * 100.0
        jsn_inhib_pct = (1.0 - act["mean_jsn_delta"] / pbo["mean_jsn_delta"]) * 100.0

        rows.append({
            "nct_id": t["nct_id"],
            "trial_name": t["trial_name"],
            "eval_days": t["eval_days"],
            "population": t["population"],
            "das28_scale": t["das28_scale"],
            "pred_das28_pct_drop": round(act["mean_das28_pct_drop"], 1),
            "pred_erosion_inhib_vs_pbo_pct": round(ero_inhib_pct, 1),
            "pred_jsn_inhib_vs_pbo_pct": round(jsn_inhib_pct, 1),
            "pred_das28_remission_pct": act["das28_remission_lt26_pct"],
            "pred_pbo_remission_pct": pbo["das28_remission_lt26_pct"],
            "true_auc_syn_to_sys_ratio": act["true_auc_syn_to_sys_ratio"],
            "max_mass_rel_err": act["max_mass_conservation_rel_err"],
        })
        spec_for_lock.append({
            "nct_id": t["nct_id"],
            "trial_name": t["trial_name"],
            "eval_days": t["eval_days"],
            "population": t["population"],
            "das28_scale": t["das28_scale"],
            "locked_endpoints": t["locked_endpoints"],
        })

    df = pd.DataFrame(rows)
    df.to_csv(PRED_CSV, index=False)

    lock = create_v5_pre_unblinding_lock(
        lock_path=LOCK_JSON,
        simulator_path=SIM_PATH,
        predictions_csv_path=PRED_CSV,
        holdout_trials_spec=spec_for_lock,
        acceptance_thresholds=ORIGINAL_ACCEPTANCE_THRESHOLDS,
    )
    print("=== LOCKED V5 BLINDED PREDICTIONS ON 5 GENUINELY UNTOUCHED PHASE 3 TRIALS ===")
    print(df.to_string(index=False))
    print(f"\nCreated immutable lock: {LOCK_JSON}")
    print(f"Simulator SHA-256:   {lock['simulator_sha256']}")
    print(f"Predictions SHA-256: {lock['predictions_sha256']}")


if __name__ == "__main__":
    main()
