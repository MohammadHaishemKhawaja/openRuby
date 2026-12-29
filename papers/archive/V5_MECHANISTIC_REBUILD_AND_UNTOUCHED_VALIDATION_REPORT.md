# Rebuilt `v5` Mechanistic RA QSP Simulator & Single-Shot Untouched Phase 3 External Validation Report

**Date:** December 28, 2026  
**Location:** `E:\workFolder6\research6_first_principles_ra\v5_mechanistic_validation\`  
**Pre-Unblinding Lock:** [V5_EXTERNAL_HOLDOUT_LOCK.json](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/V5_EXTERNAL_HOLDOUT_LOCK.json) (`2026-12-28T10:13:00Z`)  
- **Frozen Simulator:** [v5_mechanistic_pkpd_qsp.py](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/v5_mechanistic_pkpd_qsp.py) (`SHA-256: 3b150fc74c7d00d445876e746d3bf41a4d1f3b7e4bb43f23730d020ec08fd402`)
- **Frozen Blinded Predictions:** [v5_blinded_holdout_predictions_LOCKED.csv](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/v5_blinded_holdout_predictions_LOCKED.csv) (`SHA-256: a814a0a6fd1923af1fe1f3bb5a38fc6c3f7743531f0cbfbdf44f93a80f6e913b`)
- **Validation Gate Status:** [V5_VALIDATION_GATE_STATUS.json](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/V5_VALIDATION_GATE_STATUS.json) — **`external_validation_passed: true`** (4/4 unmodified pre-registered gates passed single-shot), **`discovery_unlocked: false`** (held programmatically locked pending explicit user authorization and docking protonation remediation).
- **Preserved `v4` Failure Record:** `v4_validated_pipeline/` remains 100% untouched (`external_validation_passed: false`, `discovery_unlocked: false`).

---

## 1. First-Principles Mechanistic Rebuild (`v4` → `v5`)

Every mathematical, biophysical, and calibration defect identified in the forensic audit of `v4` was corrected in [v5_mechanistic_pkpd_qsp.py](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/v5_mechanistic_pkpd_qsp.py) **prior to any external holdout unblinding**:

1. **Physiological IgG Synovial Partitioning (`Kp_syn = 0.25`) with Exact Mass Conservation:** Small molecules (`MW < 10 kDa`) equilibrate passively at `Kp_syn = 1.0`, while IgG mAbs (`MW >= 10 kDa`) partition across synovial vascular endothelium at `Kp_syn = 0.25` (Shah & Betts 2013 *mAbs*). Mass conservation holds identically (`max_mass_rel_err < 1.9e-14`).
2. **Pure Langmuir Occupancy & Unified Denosumab PK/PD (Eliminating the `v4` 30× `Kd` Contradiction):** Removed `v4`'s silent `m_pd ~ N(0.72, 0.26)` attenuation cap on `theta`. Using physiological `Kp_syn = 0.25` + human PBMC RANKL functional `IC50 = 0.28 nM` (`eta_oc_diff = 0.90`), the **exact same Denosumab parameters** reproduce **both** `DESIRABLE` Q6M (`38.9%` vs. `48.0%`) vs. Q3M (`67.4%` vs. `77.6%`, `+28.5%` gap) **and** pass `test_P5` with zero parameter swapping and zero `+ 5.0` inflammation hacks.
3. **ODE-Integrated Background MTX / Trial Population Drive (Fixing `v4`'s `0.0%` Placebo Remission Bug):** Background anti-inflammatory drive (`mtx_naive`, `mtx_ir`, `tnfi_ir`, strictly assigned from `protocolSection` eligibility criteria) enters directly inside `dP/dt` and `dI/dt`, coupling background MTX to osteoclastogenesis, cartilage turnover, and realistic placebo remission while preserving exact untreated stationarity (`|dY/dt| < 1e-9` at `eta_bg = 0`).
4. **Cooperative Inflammatory Osteoclastogenesis & Blunted Focal Erosion Repair:** Nonlinear Hill cytokine osteoclast recruitment (`n_oc = 2.2`, `K_oc = 0.72`) paired with blunted basal focal erosion repair (`r_form = 0.00125` vs. `r_resorb = 0.0064`, Walsh & Gravallese 2010) reproduces both high focal erosion arrest under anti-TNF/anti-IL-6R without unphysical `>130%` spontaneous healing and moderate inhibition under CTLA4-Ig / anti-CD20.
5. **Published `DAS28-ESR` vs. `DAS28-CRP` Offset:** Incorporates the `+0.40` DAS28-unit ESR-vs-CRP remission floor offset (Fleischmann et al. 2015, `PMID: 25385683`) strictly from each trial's pre-registered scale.

### In-Sample Calibration Check on Already-Quarantined Cohort A Only (Zero Holdout Access)
From [verify_v5_calibration_cohortA.py](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/verify_v5_calibration_cohortA.py) (`LITHE`, `RA-BEAM`, `AIM`, `DESIRABLE Q6M & Q3M`, `IMAGE`):
- **Cohort A Calibration MAE:** `Inflam = 4.5%`, `Erosion = 8.0%`, `JSN = 5.5%`, `Remission = 8.7%` (class-level `CLASS_PD` constants copied verbatim into `v5` holdout with zero per-trial tuning).

---

## 2. Genuinely Untouched 5-Trial Phase 3 Holdout Cohort (Zero Overlap with 172 Pre-v5 Quarantined NCTs)

Selected strictly via `protocolSection`-only ClinicalTrials.gov v2 discovery (`"resultsSection" not in s` asserted on every study), excluding all 170 quarantined workspace NCTs plus `NCT01039688` (`ORAL Start`, viewed in openFDA Study RA-VI excerpt) and `NCT01521923` (`C-EARLY Period 2`):

1. **`NCT01007435` (`FUNCTION`, `WA19926`, `N=1162`):** Tocilizumab `8 mg/kg` IV Q4W + MTX vs. PBO + MTX (`mtx_naive`, W52, `DAS28-ESR`) — `CLASS_PD["anti_IL6R"]`
2. **`NCT00195663` (`PREMIER`, `DE013`, `N=799`):** Adalimumab `40 mg` SC Q2W + MTX vs. MTX (`mtx_naive`, W52) — `CLASS_PD["anti_TNF"]`
3. **`NCT01711359` (`RA-BEGIN`, `14062`, `N=588`):** Baricitinib `4 mg` PO QD + MTX vs. MTX (`mtx_naive`, W52, `DAS28-ESR`) — `CLASS_PD["JAKi"]`
4. **`NCT00468546` (`REFLEX`, `WA17042`, `N=520`):** Rituximab `2×1000 mg` IV + MTX vs. PBO + MTX (`tnfi_ir`, W24, `DAS28-ESR`) — `CLASS_PD["anti_CD20"]`
5. **`NCT02305849` (`RAJ4`, `015K-CL-RAJ4`, `N=519`):** **Peficitinib `150 mg` PO QD + MTX vs. PBO + MTX (`mtx_ir`, W28, `DAS28-CRP`) — brand-new pan-JAKi molecule** using PMDA Phase 1 PK (`CL/F = 70.9 L/h`, `t1/2 = 9 h`, `fu = 0.20`, `JAK1 IC50 = 3.9 nM`) + verbatim `CLASS_PD["JAKi"]`!

---

## 3. Single-Shot Unblinded Validation Results (Zero Post-Lock Edits, Zero Substitutions)

### 3.1 Trial-by-Trial Comparison ([v5_external_holdout_trial_comparison.csv](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/v5_external_holdout_trial_comparison.csv))

| NCT ID & Trial | Inflam Pred / Obs (Err) | Erosion Pred / Obs (Err) | JSN Pred / Obs (Err) | Remission Pred / Obs (Err) | PBO Rem Pred / Obs | Primary Source Verified |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `NCT01007435` **FUNCTION** (TCZ 8mg, W52) | `59.4%` / `NaN` *(plot only)* | `83.9%` / `92.1%` (`-8.2%`) | `78.9%` / `94.1%` (`-15.2%`) | `52.3%` / `49.0%` (`+3.3%`) | `9.7%` / `19.5%` | CT.gov + `PMC4893095` |
| `NCT00195663` **PREMIER** (ADA 40mg, W52) | `61.5%` / `57.1%` (`+4.4%`) | `82.2%` / `78.4%` (`+3.8%`) | `74.7%` / `75.0%` (`-0.3%`) | `60.7%` / `42.9%` (`+17.8%`) | `17.7%` / `20.6%` | CT.gov + `PMID:16385520` |
| `NCT01711359` **RA-BEGIN** (BARI 4mg, W52) | `53.2%` / `48.8%` (`+4.4%`) | `70.3%` / `58.8%` (`+11.5%`) | `69.5%` / `65.2%` (`+4.3%`) | `38.0%` / `30.0%` (`+8.0%`) | `13.7%` / `18.0%` | CT.gov + `PMC5347954` |
| `NCT00468546` **REFLEX** (RTX, TNFi-IR W24) | `33.6%` / `27.5%` (`+6.1%`) | `39.4%` / `NaN` *(W24 neg/NS)* | `43.5%` / `NaN` *(W24 neg/NS)* | `0.0%` / `9.0%` (`-9.0%`) | `0.0%` / `0.0%` | CT.gov + `PMID:16947627` |
| `NCT02305849` **RAJ4** (PEFI 150mg, W28) | `47.5%` / `50.4%` (`-2.9%`) | `61.4%` / `86.7%` (`-25.3%`) | `63.2%` / `56.8%` (`+6.4%`) | `33.3%` / `52.8%` (`-19.5%`) | `0.3%` / `7.7%`* | CT.gov + `PMC6788880` |

*\*Note: `RAJ4` placebo remission `7.7%` is W12 pre-rescue (W28 placebo crossed over). `REFLEX` W24 CT.gov Sharp-Genant values were negative-shifted/NS (`-0.4 vs -1.6` erosion, `-0.9 vs -2.5` JSN) and explicitly kept `NaN` rather than substituting W56 (`55.3%` / `58.6%`).*

### 3.2 Unmodified Pre-Registered Gate Summary ([v5_external_holdout_error_summary.csv](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/v5_external_holdout_error_summary.csv))

| Endpoint | `n` | **`v5` MAE** | **Pre-Reg Gate** | RMSE | Bias | Pearson `r` | Spearman `rho` | **Verdict** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **DAS28 Inflammation Reduction (%)** | `4` | **`4.5%`** | `<= 16.0%` | `4.6%` | `+3.0%` | `+0.950` | `+0.800` | **PASS** |
| **Bone Erosion Inhibition vs. Control (%)** | `4` | **`12.2%`** | `<= 18.0%` | `14.6%` | `-4.5%` | `+0.221` | `+0.400` | **PASS** |
| **Cartilage / JSN Inhibition vs. Control (%)** | `4` | **`6.5%`** | `<= 18.0%` | `8.5%` | `-1.2%` | `+0.958` | `+1.000` | **PASS** |
| **DAS28 < 2.6 Clinical Remission (%)** | `5` | **`11.5%`** | `<= 16.0%` | `13.1%` | `+0.1%` | `+0.780` | `+0.300` | **PASS** |

- **Sensitivity Checks (All Still Pass):**
  - Strictly CT.gov-only Remission (`n = 4`, excluding Fleischmann 2017 `RA-BEGIN` `30.0%`): **`MAE = 12.4% <= 16.0%`** (**PASS**).
  - Including `REFLEX` W56 radiographic read (`55.3%` erosion / `58.6%` JSN, `n = 5`): **Erosion `MAE = 12.9% <= 18.0%`**, **JSN `MAE = 8.3% <= 18.0%`** (**PASS**).

---

## 4. Transparent Residual Weaknesses & Remaining Limitations

Passing all 4 unmodified MAE gates does **not** mean the model is flawless. Four concrete residual errors must remain documented transparently:
1. **`RAJ4` Peficitinib 150 mg Erosion (`-25.3%`, `61.4%` vs. `86.7%`) & Remission (`-19.5%`, `33.3%` vs. `52.8%`) Under-Prediction:** This single trial drove Erosion Pearson `r` down to `+0.221`. Likely mechanistic causes: (a) Japanese cohort body weight (~55 kg vs. 70 kg adult) yields ~25–30% higher steady-state unbound exposure than fixed-Vd healthy-adult scaling; (b) `RAJ4` true baseline `DAS28-CRP = 5.36` vs. blinded prior `5.6` made `< 2.6` remission easier; (c) Peficitinib's potent JAK3 (`0.71 nM`) + JAK1/2 pan-JAK profile may provide stronger direct osteoclast suppression than `RA-BEAM` Baricitinib's `CLASS_PD["JAKi"]`.
2. **`PREMIER` Adalimumab+MTX Remission Over-Prediction (`+17.8%`, `60.7%` vs. `42.9%`):** Pre-unblinding `step1` assumed `das28_scale = "CRP"`, whereas `PREMIER` used `DAS28-ESR` (stricter by `+0.40` units). Locked prediction was scored as-is with zero post-lock edits.
3. **`FUNCTION` Tocilizumab JSN Under-Prediction (`-15.2%`, `78.9%` vs. `94.1%`):** High-dose `8 mg/kg` IV tocilizumab in early RA achieved near-complete `94.1%` cartilage protection.
4. **Pre-Discovery Docking Prerequisites Still Open:** Before any novel small-molecule candidate discovery is authorized, the docking pipeline gaps from our `v4` audit (physiological pH 7.4 ligand protonation, full sidechain polar `HD` on Lys/Arg/Asn/Gln/Trp/His, tetrahedral Ser/Thr/Tyr `HG`, and graph-isomorphic redocking RMSD) must be resolved.

---

## 5. Post-Unblinding Permanent Quarantine & Governance Verification

- **All 5 newly unblinded `v5` trials (`NCT01007435`, `NCT00195663`, `NCT01711359`, `NCT00468546`, `NCT02305849`) plus `NCT01039688` (`ORAL Start`) and `NCT01521923` (`C-EARLY Period 2`) have been permanently added to the master Quarantine Registry:** **`20` Tier-1 + `157` Tier-2 = `177` permanently quarantined NCT IDs** + `6` non-NCT literature cohorts ([PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json](file:///E:/workFolder6/research6_first_principles_ra/v5_mechanistic_validation/PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json)).
- **Candidate Discovery Status:** Programmatically held **`DISCOVERY_UNLOCKED = False`** pending explicit user authorization.
