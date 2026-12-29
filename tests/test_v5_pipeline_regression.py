"""
OpenRuby v5 Standalone Mechanistic, Pharmacological & Anti-Leakage Regression Suite
===================================================================================
Portable 20-test verification suite for the openRubyRA GitHub repository.
Run from repository root:
    python -W default -m unittest tests/test_v5_pipeline_regression.py -v
"""
from __future__ import annotations

import inspect
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
SIM_DIR = REPO_ROOT / "simulator"
VAL_DIR = SIM_DIR / "validation"
AUDIT_DIR = REPO_ROOT / "audit_evidence"

sys.path.insert(0, str(SIM_DIR))
sys.path.insert(0, str(AUDIT_DIR))

from v5_mechanistic_pkpd_qsp import (
    DrugPKPD,
    KP_SYN_MAB,
    KP_SYN_SM,
    simulate_patient_trajectory,
    simulate_virtual_cohort,
)
from v5_governance_guard import (
    ORIGINAL_ACCEPTANCE_THRESHOLDS,
    assert_v5_discovery_unlocked,
    assert_v5_holdout_clean,
    create_v5_pre_unblinding_lock,
    load_v5_pre_lock_quarantine,
    scan_historical_workspace_ncts,
    verify_v5_lock_integrity,
)

# Unified physiological Denosumab parameters (IDENTICAL to calibration — ZERO Kd cheat!)
DENOSUMAB_Q6M = DrugPKPD(
    name="Denosumab 60mg SC Q6M", route="systemic", dose_mg=60.0, mw_g_mol=147000.0,
    interval_days=180.0, F_bioavail=0.62, ka_per_day=0.25, Vd_L=5.2, t_half_days=25.4,
    fu_plasma=1.0, Kd_nM=0.28, eta_oc_diff=0.90,
)
DENOSUMAB_Q3M = DrugPKPD(
    name="Denosumab 60mg SC Q3M", route="systemic", dose_mg=60.0, mw_g_mol=147000.0,
    interval_days=90.0, F_bioavail=0.62, ka_per_day=0.25, Vd_L=5.2, t_half_days=25.4,
    fu_plasma=1.0, Kd_nM=0.28, eta_oc_diff=0.90,
)
PLACEBO = DrugPKPD(
    name="Placebo", route="placebo", dose_mg=0.0, mw_g_mol=454.0,
    interval_days=7.0, F_bioavail=1.0, ka_per_day=1.0, Vd_L=40.0,
    t_half_days=1.0, fu_plasma=1.0, Kd_nM=10.0,
)


class TestA_MathematicalInvariants(unittest.TestCase):
    def test_M0_falsified_v3_simulator_still_blocked(self):
        """Falsified v3 simulator must remain permanently blocked."""
        import v3_calibrated_qsp as v3q
        with self.assertRaises(RuntimeError):
            v3q.simulate_arm_v3("test", {})

    def test_M1_exact_untreated_stationarity(self):
        """Untreated baseline (eta_bg=0, dose=0) must exhibit ZERO drift over 3 years (<1e-9)."""
        res = simulate_patient_trajectory(PLACEBO, t_end_days=1095.0, patient_mult={"eta_bg": 0.0})
        Y = res["Y"]
        for idx, name in [(4, "P"), (5, "I"), (6, "M_OM"), (7, "N_OC"), (8, "OB")]:
            drift = float(np.max(np.abs(Y[idx] - Y[idx, 0])))
            self.assertLess(drift, 1e-9, f"Untreated state {name} drifted by {drift}")

    def test_M2_no_ode_state_clamping_and_positivity(self):
        """ODE RHS must contain zero np.clip calls and keep all biological states >= 0."""
        src = inspect.getsource(simulate_patient_trajectory)
        self.assertNotIn("np.clip", src)
        res = simulate_patient_trajectory(DENOSUMAB_Q3M, t_end_days=365.0)
        for idx in range(9):
            self.assertGreaterEqual(float(np.min(res["Y"][idx])), -1e-9)

    def test_M3_exact_pk_mass_conservation(self):
        """Total administered molar dose must equal A_depot + A_syn + A_sys + A_elim (<1e-5 rel err)."""
        for drug in (
            DENOSUMAB_Q6M,
            DrugPKPD(
                name="SmallMol", route="systemic", dose_mg=10.0, mw_g_mol=400.0,
                interval_days=1.0, F_bioavail=0.80, ka_per_day=8.0, Vd_L=60.0,
                t_half_days=0.4, fu_plasma=0.5, Kd_nM=5.0, eta_syn_I=0.5,
            ),
            DrugPKPD(
                name="MineralProdrug", route="mineral_prodrug", dose_mg=25.0, mw_g_mol=600.0,
                interval_days=28.0, F_bioavail=0.90, ka_per_day=1.0, Vd_L=40.0,
                t_half_days=0.5, fu_plasma=0.25, Kd_nM=5.0, f_mineral_bind=0.65,
                k_cleave_per_day=0.02, eta_syn_I=0.5,
            ),
        ):
            res = simulate_patient_trajectory(drug, t_end_days=180.0, eval_dt_days=2.0)
            self.assertLess(res["mass_rel_err"], 1e-5, f"Mass conservation failed for {drug.name}")

    def test_M4_small_molecule_passive_auc_unity_and_mab_igG_sieving(self):
        """Small molecules equilibrate at synovial/systemic AUC ~ 1.0, whereas IgG mAbs partition at Kp_syn ~ 0.25."""
        sm = DrugPKPD(
            name="PassiveSM", route="systemic", dose_mg=10.0, mw_g_mol=400.0,
            interval_days=1.0, F_bioavail=1.0, ka_per_day=12.0, Vd_L=50.0,
            t_half_days=0.5, fu_plasma=0.5, Kd_nM=10.0,
        )
        res_sm = simulate_patient_trajectory(sm, t_end_days=30.0, eval_dt_days=0.25)
        self.assertAlmostEqual(res_sm["true_auc_syn_to_sys_ratio"], KP_SYN_SM, delta=0.05)

        mab = DrugPKPD(
            name="PassiveIgG", route="systemic", dose_mg=200.0, mw_g_mol=148000.0,
            interval_days=14.0, F_bioavail=0.75, ka_per_day=0.30, Vd_L=6.0,
            t_half_days=14.0, fu_plasma=1.0, Kd_nM=1.0,
        )
        res_mab = simulate_patient_trajectory(mab, t_end_days=180.0, eval_dt_days=1.0)
        self.assertAlmostEqual(res_mab["true_auc_syn_to_sys_ratio"], KP_SYN_MAB, delta=0.03)

    def test_M5_per_patient_normalization_no_squared_heterogeneity(self):
        """Scaling m_ob by 2x keeps untreated OB / OB0 == 100.0%."""
        res = simulate_patient_trajectory(PLACEBO, t_end_days=365.0, patient_mult={"m_ob": 2.0, "eta_bg": 0.0})
        self.assertAlmostEqual((res["Y"][8, -1] / res["OB0"]) * 100.0, 100.0, places=6)

    def test_M6_high_autoimmune_patient_no_sign_flip(self):
        """Patients with P0 = 2.0 remain strictly stationary without sign flip."""
        res = simulate_patient_trajectory(PLACEBO, t_end_days=365.0, patient_mult={"m_auto": 2.0, "eta_bg": 0.0})
        self.assertLess(float(np.max(np.abs(res["Y"][4] - 2.0))), 1e-9)

    def test_M7_vectorized_cohort_matches_scalar_trajectory(self):
        """Vectorized cohort ODE engine (RK45) matches scalar trajectory (LSODA) within <1e-3."""
        drug = DrugPKPD(
            name="ParityCheck", route="systemic", dose_mg=40.0, mw_g_mol=148000.0,
            interval_days=14.0, F_bioavail=0.64, ka_per_day=0.28, Vd_L=5.5,
            t_half_days=14.0, fu_plasma=1.0, Kd_nM=0.10, eta_auto_P=0.24, eta_syn_I=0.42, eta_oc_diff=0.48,
        )
        rng = np.random.default_rng(77)
        pm = {
            "m_auto": float(rng.lognormal(0.0, 0.25, size=1)[0]),
            "m_oc": float(rng.lognormal(0.0, 0.35, size=1)[0]),
            "m_ob": float(rng.lognormal(0.0, 0.22, size=1)[0]),
            "m_cart": float(rng.lognormal(0.0, 0.35, size=1)[0]),
            "m_cl": float(rng.lognormal(0.0, 0.25, size=1)[0]),
            "m_path": float(np.clip(rng.lognormal(0.0, 0.36, size=1)[0], 0.20, 1.55)),
            "eta_bg": float(np.clip(rng.normal(0.14, 0.14, size=1)[0], 0.0, 0.55)),
        }
        sc = simulate_patient_trajectory(drug, t_end_days=180.0, patient_mult=pm, eval_dt_days=1.0)
        vc = simulate_virtual_cohort(drug, n_patients=1, t_end_days=180.0, trial_population="mtx_ir", seed=77)
        self.assertAlmostEqual(vc["mean_erosion_delta"], float(sc["Y"][9, -1]), delta=1e-3)
        self.assertAlmostEqual(vc["mean_jsn_delta"], float(sc["Y"][10, -1]), delta=1e-3)


class TestB_PharmacologicalInvariants(unittest.TestCase):
    def test_P1_molar_kd_potency_coupling(self):
        """Degrading Kd from 5 nM to 50,000 nM at fixed dose must collapse efficacy."""
        potent = DrugPKPD(
            name="Potent", route="systemic", dose_mg=5.0, mw_g_mol=400.0,
            interval_days=1.0, F_bioavail=0.8, ka_per_day=10.0, Vd_L=60.0,
            t_half_days=0.5, fu_plasma=0.5, Kd_nM=5.0, eta_syn_I=0.60,
        )
        weak = DrugPKPD(
            name="Weak", route="systemic", dose_mg=5.0, mw_g_mol=400.0,
            interval_days=1.0, F_bioavail=0.8, ka_per_day=10.0, Vd_L=60.0,
            t_half_days=0.5, fu_plasma=0.5, Kd_nM=50000.0, eta_syn_I=0.60,
        )
        r_p = simulate_patient_trajectory(potent, t_end_days=90.0)
        r_w = simulate_patient_trajectory(weak, t_end_days=90.0)
        self.assertLess(r_p["Y"][5, -1] / r_p["I0"], 0.55)
        self.assertGreater(r_w["Y"][5, -1] / r_w["I0"], 0.98)

    def test_P2_noncleavable_mineral_prodrug_zero_intracellular_activity(self):
        """Uncleaved bisphosphonate conjugate (k_cleave=0) has zero synovial free warhead."""
        nc = DrugPKPD(
            name="NonCleavable", route="mineral_prodrug", dose_mg=50.0, mw_g_mol=600.0,
            interval_days=28.0, F_bioavail=1.0, ka_per_day=1.0, Vd_L=40.0,
            t_half_days=0.5, fu_plasma=0.25, Kd_nM=5.0, f_mineral_bind=1.0,
            k_cleave_per_day=0.0, eta_syn_I=0.70,
        )
        res = simulate_patient_trajectory(nc, t_end_days=60.0)
        self.assertAlmostEqual(float(np.max(res["C_free_syn_nM"])), 0.0, places=9)
        self.assertAlmostEqual(res["Y"][5, -1] / res["I0"], 1.0, places=6)

    def test_P3_cleaved_mineral_prodrug_rapid_synovial_efflux(self):
        """Cleaved small-molecule warhead still clears rapidly across synovium (< 5x AUC ratio)."""
        cl = DrugPKPD(
            name="Cleavable", route="mineral_prodrug", dose_mg=50.0, mw_g_mol=600.0,
            interval_days=28.0, F_bioavail=1.0, ka_per_day=1.0, Vd_L=40.0,
            t_half_days=0.5, fu_plasma=0.25, Kd_nM=5.0, f_mineral_bind=0.80,
            k_cleave_per_day=0.03, eta_syn_I=0.60,
        )
        res = simulate_patient_trajectory(cl, t_end_days=90.0)
        self.assertLess(res["true_auc_syn_to_sys_ratio"], 5.0)

    def test_P4_osteoclast_depletion_couples_ob_and_rebounds(self):
        """Upstream RANKL blockade reduces coupled OB activity and causes post-washout osteomorph rebound."""
        res = simulate_patient_trajectory(DENOSUMAB_Q3M, t_end_days=540.0, dosing_stop_day=270.0)
        T, Y = res["t_days"], res["Y"]
        on_tx = np.argmin(np.abs(T - 210.0))
        self.assertLess(Y[8, on_tx] / res["OB0"], 0.70)
        post = T > 300.0
        self.assertGreater(float(np.max(Y[7, post])) / res["NOC0"], 1.10)

    def test_P5_unified_denosumab_q3m_beats_q6m_no_kd_cheat(self):
        """Using identical physiological Denosumab parameters (Kd=0.28 nM, Kp_syn=0.25), Q3M beats Q6M by >15% pts."""
        pbo = simulate_patient_trajectory(PLACEBO, t_end_days=365.0)
        q6m = simulate_patient_trajectory(DENOSUMAB_Q6M, t_end_days=365.0)
        q3m = simulate_patient_trajectory(DENOSUMAB_Q3M, t_end_days=365.0)
        inh_q6m = (1.0 - q6m["Y"][9, -1] / pbo["Y"][9, -1]) * 100.0
        inh_q3m = (1.0 - q3m["Y"][9, -1] / pbo["Y"][9, -1]) * 100.0
        self.assertGreater(inh_q3m - inh_q6m, 15.0)
        self.assertGreater(inh_q6m, 35.0)
        self.assertLess(inh_q6m, 65.0)

    def test_P6_mtx_naive_placebo_produces_realistic_remission_inside_ode(self):
        """MTX-naive control arm achieves realistic 10-38% DAS28<2.6 remission from ODE-integrated MTX."""
        pbo_naive = simulate_virtual_cohort(PLACEBO, n_patients=200, t_end_days=365.0, baseline_das28_mean=6.3, trial_population="mtx_naive", das28_scale="CRP", seed=42)
        pbo_ir = simulate_virtual_cohort(PLACEBO, n_patients=200, t_end_days=365.0, baseline_das28_mean=6.3, trial_population="mtx_ir", das28_scale="CRP", seed=42)
        self.assertGreaterEqual(pbo_naive["das28_remission_lt26_pct"], 10.0)
        self.assertLessEqual(pbo_naive["das28_remission_lt26_pct"], 38.0)
        self.assertLess(pbo_ir["das28_remission_lt26_pct"], pbo_naive["das28_remission_lt26_pct"])


class TestC_AntiDataLeakageGovernance(unittest.TestCase):
    def test_L1_all_170_plus_quarantined_trials_barred_from_v5(self):
        """All 177 permanently quarantined NCTs (incl. BOTH C-EARLY & C-OPERA, ORAL Start, C-EARLY P2) are barred."""
        q = load_v5_pre_lock_quarantine()
        self.assertGreaterEqual(len(q), 177)
        for nct in (
            "NCT00106535", "NCT01710358", "NCT00048568", "NCT01973569", "NCT00299104",
            "NCT01061736", "NCT00847613", "NCT00152386", "NCT02629159", "NCT00264550",
            "NCT00195702", "NCT01519791", "NCT01451203", "NCT00122382",
            "NCT01039688", "NCT01521923",
        ):
            with self.assertRaises(PermissionError, msg=f"Failed to bar quarantined trial {nct}!"):
                assert_v5_holdout_clean([nct])

    def test_L2_v5_lock_enforces_original_unmodified_thresholds(self):
        """Attempting to relax acceptance thresholds raises ValueError."""
        with tempfile.TemporaryDirectory() as td:
            sf, pf, lf = os.path.join(td, "s.py"), os.path.join(td, "p.csv"), os.path.join(td, "l.json")
            Path(sf).write_text("x=1", encoding="utf-8")
            Path(pf).write_text("a\n1", encoding="utf-8")
            spec = [{"nct_id": "NCT99999999", "locked_endpoints": {
                "primary_inflam_metric": "a", "primary_erosion_metric": "b",
                "primary_jsn_metric": "c", "primary_remission_metric": "d",
            }}]
            bad_thresh = dict(ORIGINAL_ACCEPTANCE_THRESHOLDS)
            bad_thresh["max_mae_erosion_pct_pts"] = 25.0
            with self.assertRaises(ValueError):
                create_v5_pre_unblinding_lock(lf, sf, pf, spec, bad_thresh)

    def test_L3_immutable_lock_prevents_overwrite_and_detects_tamper(self):
        """Lockfile cannot be overwritten and detects post-lock simulator/prediction edits."""
        with tempfile.TemporaryDirectory() as td:
            sf, pf, lf = os.path.join(td, "s.py"), os.path.join(td, "p.csv"), os.path.join(td, "l.json")
            Path(sf).write_text("x=1", encoding="utf-8")
            Path(pf).write_text("a\n1", encoding="utf-8")
            spec = [{"nct_id": "NCT99999999", "locked_endpoints": {
                "primary_inflam_metric": "a", "primary_erosion_metric": "b",
                "primary_jsn_metric": "c", "primary_remission_metric": "d",
            }}]
            create_v5_pre_unblinding_lock(lf, sf, pf, spec)
            with self.assertRaises(FileExistsError):
                create_v5_pre_unblinding_lock(lf, sf, pf, spec)
            Path(sf).write_text("x=2", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                verify_v5_lock_integrity(lf)

    def test_L4_live_v5_lock_untampered_and_v5_trials_now_quarantined_for_v6(self):
        """Live v5 lock SHA-256 hashes untampered, zero pre-v5 overlap, all 5 v5 trials quarantined for v6+."""
        live_lock = VAL_DIR / "V5_EXTERNAL_HOLDOUT_LOCK.json"
        live_gate = VAL_DIR / "V5_VALIDATION_GATE_STATUS.json"
        lock = verify_v5_lock_integrity(live_lock)
        self.assertEqual(len(lock["holdout_trials_spec"]), 5)
        hist = scan_historical_workspace_ncts()
        q = load_v5_pre_lock_quarantine()
        self.assertGreaterEqual(len(q), 177)
        for nct in ("NCT01007435", "NCT00195663", "NCT01711359", "NCT00468546", "NCT02305849"):
            self.assertNotIn(nct, hist, f"{nct} found in pre-v5 archived evidence!")
            self.assertIn(nct, q, f"Unblinded v5 trial {nct} must be permanently quarantined!")
            with self.assertRaises(PermissionError):
                assert_v5_holdout_clean([nct])
        with self.assertRaises(PermissionError):
            assert_v5_discovery_unlocked(live_gate)

    def test_L5_discovery_gate_stays_blocked_on_failure(self):
        """Discovery gate raises PermissionError unless all 4 criteria pass and unlocked."""
        with tempfile.TemporaryDirectory() as td:
            gf = Path(td) / "gate.json"
            with self.assertRaises(PermissionError):
                assert_v5_discovery_unlocked(gf)
            gf.write_text(json.dumps({"regression_tests_passed": True, "external_validation_passed": False, "discovery_unlocked": False}), encoding="utf-8")
            with self.assertRaises(PermissionError):
                assert_v5_discovery_unlocked(gf)

    def test_L6_preserved_v4_lock_and_failure_status_untouched(self):
        """Preserved v4 failure gate remains untouched and locked."""
        v4_gate = AUDIT_DIR / "V4_VALIDATION_GATE_STATUS.json"
        st = json.loads(v4_gate.read_text(encoding="utf-8"))
        self.assertFalse(st["external_validation_passed"])
        self.assertFalse(st["discovery_unlocked"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
