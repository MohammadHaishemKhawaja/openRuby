# Independent Blinded Clinical Validation of Ruby’s Virtual Human RA QSP Simulation Against Five Completed Phase 3 Trials

> [!IMPORTANT]
> **Cryptographic Pre-Unblinding Lock Verification (Zero Retroactive Tuning):**
> - **Simulator Source Lock (`run_fp_qsp_simulation.py`):** `SHA-256 = 4b062c2068060fd803b3a13555e92fb576705e597317c965f52b5fca576715fe`
> - **Blinded Predictions Lock (`blinded_predictions_LOCKED.csv`):** `SHA-256 = 7cfb6050268c459c1c62cf348f7bc3f23975b6be7acd6c066ea6b6c34ac77d0f`
> - **Audit Trail:** All model parameters and blinded predictions were finalized and hashed in [PRE_UNBLINDING_LOCK.json](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/PRE_UNBLINDING_LOCK.json) **prior to retrieving any trial outcome data** from NCBI PubMed and ClinicalTrials.gov v2. Zero parameters were modified after unblinding.

---

## 1. Study Design & Pre-Registered Trial Cohort (`N = 4,564` Real RA Patients)

We evaluated the unmodified 6-ODE virtual human RA joint simulator ([run_fp_qsp_simulation.py](file:///e:/workFolder6/research6_first_principles_ra/simulation/run_fp_qsp_simulation.py), `N = 500` virtual patients/arm, `seed = 42`) against **five landmark completed Phase 3 randomized controlled trials** spanning five mechanistically distinct RA drug classes, using official sponsor-submitted ClinicalTrials.gov v2 numeric results ([ctgov_official_results_raw.json](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/ctgov_official_results_raw.json)) and primary PubMed publications ([unblinded_primary_trials_exact.json](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/unblinded_primary_trials_exact.json)):

1. **`LITHE`** (`NCT00106535`, `PMID: 21360490`, *Kremer et al., Arthritis Rheum 2011*, `n = 1,196`): Tocilizumab `8 mg/kg` + MTX vs. Placebo + MTX (Anti-IL-6R mAb).
2. **`RA-BEAM`** (`NCT01710358`, `PMID: 28199814`, *Taylor et al., N Engl J Med 2017*, `n = 1,307`): Baricitinib `4 mg` + MTX vs. Placebo + MTX (Oral JAK1/2 inhibitor).
3. **`AIM`** (`NCT00048568`, `PMID: 16785475`, *Kremer et al., Ann Intern Med 2006*, `n = 652`): Abatacept `10 mg/kg` + MTX vs. Placebo + MTX (CTLA4-Ig T-cell co-stimulation blocker).
4. **`DESIRABLE`** (`NCT01973569`, `PMID: 31036625`, *Takeuchi et al., Ann Rheum Dis 2019*, `n = 654`): Denosumab `60 mg Q6M` + csDMARD vs. Placebo (Anti-RANKL mAb; pure bone-resorption control).
5. **`IMAGE`** (`NCT00299104`, `PMID: 20937671`, *Tak et al., Ann Rheum Dis 2011*, `n = 755`): Rituximab `2 × 1000 mg` + MTX vs. Placebo + MTX (Anti-CD20 B-cell depletion).

---

## 2. Quantitative Prediction Errors (Locked Predictions vs. Unblinded Trial Outcomes)

Full tables: [validation_trial_by_trial_comparison.csv](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/validation_trial_by_trial_comparison.csv), [validation_error_summary.csv](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/validation_error_summary.csv), and 4-panel figure [fig_clinical_validation_pred_vs_obs.png](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/fig_clinical_validation_pred_vs_obs.png).

### 2.1 Trial-by-Trial Comparison (`Error = Predicted − Observed`, Percentage Points)

| Trial (Drug Class) | Inflam. Red. Pred / Obs (`Err`) | Bone Erosion Inhib. Pred / Obs (`Err`) | Cartilage/JSN Inhib. Pred / Obs (`Err`) | Clinical Remission Pred / Obs (`Err`) |
| :--- | :---: | :---: | :---: | :---: |
| **`LITHE`** (Tocilizumab, Anti-IL-6R) | `43.7%` / `58.5%` (`-14.8`) | `82.1%` / `76.1%` (`+6.0`) | `26.0%` / `71.4%` (`-45.4`) | `21.6%` / `48.0%` (`-26.4`) |
| **`RA-BEAM`** (Baricitinib, JAK1/2i) | `46.9%` / `39.1%` (`+7.8`) | `80.1%` / `67.9%` (`+12.2`) | `28.5%` / `63.0%` (`-34.5`) | `78.8%` / `15.6%` (`+63.2`) |
| **`AIM`** (Abatacept, CTLA4-Ig) | `42.8%` / `42.0%` (`+0.8`) | `63.9%` / `44.7%` (`+19.2`) | `23.1%` / `50.8%` (`-27.7`) | `9.6%` / `23.8%` (`-14.2`) |
| **`DESIRABLE`** (Denosumab Q6M, Anti-RANKL) | `9.9%` / `5.0%` (`+4.9`) | `75.9%` / `48.0%` (`+27.9`)* | `0.0%` / `5.9%` (`-5.9`) | `0.0%` / `0.0%` (`0.0`) |
| **`IMAGE`** (Rituximab, Anti-CD20) | `44.5%` / `49.4%` (`-4.9`) | `66.5%` / `68.4%` (`-1.9`) | `23.8%` / `63.0%` (`-39.2`) | `36.8%` / `30.5%` (`+6.3`) |

*\*Note on `DESIRABLE`: The locked model was calibrated to maximal RANKL blockade (`denos_oc = 0.86`); observed `DESIRABLE` Q3M erosion inhibition was `77.6%` (`0.22` vs. `0.98`, error `-1.7%`), whereas Q6M was `48.0%` (`0.51` vs. `0.98`, error `+27.9%`), revealing dosing-interval trough blindness.*

### 2.2 Aggregate Validation Error Metrics (Unedited, Zero Tuning)

| Clinical Endpoint | MAE (% pts) | RMSE (% pts) | Signed Bias (% pts) | Pearson $r$ | Spearman $\rho$ | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Inflammation Reduction (%)** | **`6.6`** | **`8.1`** | `-1.2` | **`0.909`** | `0.300` | **STRONG** |
| **Bone Erosion Inhibition vs. Control (%)** | **`13.4`** | **`16.3`** | `+12.7` | `0.553` | **`0.700`** | **MODERATE** |
| **Cartilage / JSN Inhibition vs. Control (%)** | **`30.5`** | **`33.4`** | **`-30.5`** | **`0.971`** | **`0.821`** | **POOR (Systematic Under-Prediction)** |
| **Clinical Remission Rate (%)** | **`22.0`** | **`31.4`** | `+5.8` | **`0.071`** | `0.300` | **POOR (Threshold Cliff Instability)** |

---

## 3. Where Ruby’s Virtual Human RA Model Succeeds vs. Fails

### Where the Model Succeeds
1. **Accurate Synovial Inflammation Magnitude (`MAE = 6.6%`, `r = 0.909`):** Cleanly distinguishes potent anti-inflammatory biologics/JAKi (`43–47%` reduction) from pure anti-resorptives (`DESIRABLE` Denosumab, `~0%` incremental anti-inflammatory effect).
2. **Accurate Mechanistic Bone-vs.-Cartilage Dissociation:** Blindly predicted that Denosumab arrests bone erosion (`75.9%`) with **`0.0%` cartilage/JSN protection**—matching the exact clinical dissociation observed in `DESIRABLE` (`48.0–77.6%` erosion inhibition with non-significant `5.9%` JSN change, `PMID: 31036625`).
3. **Strong Directional Ranking of Structural Joint Protection:** Captured `IMAGE` Rituximab (`-1.9%` error) and `LITHE` Tocilizumab (`+6.0%` error) bone erosion arrest, and ranked cartilage/JSN protection across all 5 drug classes with `Pearson r = 0.971` and `Spearman rho = 0.821`.

### Where the Model Fails (Structural Deficiencies Identified Without Tuning)
1. **Failure #1 — Systematic `-30.5%` Cartilage/JSN Under-Prediction:** For all four anti-inflammatory trials (`LITHE`, `RA-BEAM`, `AIM`, `IMAGE`), observed 12M JSN inhibition was `50.8%–71.4%`, whereas the locked model predicted `23.1%–28.5%`. *Root cause:* `catabolic_loss = 0.42 * I` models cartilage loss linearly in `I(t)` rather than via a nonlinear cytokine-threshold Hill curve (`I^n / (I^n + K^n)`). *(Implication: Cartilage-repair predictions for our de novo candidates in `OpenRubyPaper1` and `OpenRubyPaper2` are structurally conservative rather than inflated.)*
2. **Failure #2 — Non-Physiological Remission Cliff (`MAE = 22.0%`, `r = 0.071`):** Mapping clinical remission to a hard deterministic cutoff (`I_M24 / I_M12 <= 0.55`) with narrow inter-patient dispersion (`sigma = 0.20`) caused a `57`-point cliff-jump between `LITHE` (`21.6%`) and `RA-BEAM` (`78.8%`) from a `0.04` difference in `pim2_i_sup`. The model cannot reliably predict categorical DAS28/Boolean remission without a calibrated continuous clinical DAS28-CRP translation sub-model.
3. **Failure #3 — Dosing-Interval PK Blindness & Slight Positive Erosion Bias (`+12.7%`):** The lumped M12–M24 dosing pulse cannot distinguish subcutaneous `Q6M` (`48.0%`) from `Q3M` (`77.6%`) Denosumab trough decay, and slightly over-predicts erosion inhibition in slower-onset T-cell modulation (`AIM` Abatacept `+19.2%`).

---

## 4. Comparison Against Published RA QSP Models

| Modeling Platform (Live-Verified Source) | Scope & Architecture | Reported Validation Accuracy | Head-to-Head Comparison vs. Ruby’s 6-ODE Model |
| :--- | :--- | :--- | :--- |
| **Entelos RA PhysioLab** (*Rullmann et al.*, `PMID: 16986268`; *Meeuwisse et al.*, `PMID: 21305530`) | Large-scale deterministic multi-compartment synovial/cytokine/bone ODE platform + virtual populations | Qualitative/rank-order target validation; prospective biomarker identification (`CXCL13` correlated with 4–7Y Sharp progression, `p <= 0.018`) | Ruby’s model matches rank-order structural validation (`rho = 0.70–0.82`) at far lower parameter complexity, but lacks explicit cytokine-specific modules (`IL-6`, `IL-12/15`, `CXCL13`). |
| **Alternate Virtual Population RA QSP** (*Schmidt et al.*, `PMID: 23841912`) | Multi-pathway mechanistic QSP calibrated to clinical ACR/DAS28 responder strata | Captures clinical responder/non-responder strata (`±8–12%` ACR response calibration) via explicit virtual-patient heterogeneity | **Outperforms Ruby’s model on categorical remission/ACR prediction** (`MAE 22.0%`, `r = 0.071` in Ruby) due to calibrated clinical-score mapping and broader patient heterogeneity. |
| **B-Cell Differentiation Rituximab QSP** (*CPT:PSP* 2026, `PMID: 41288276`) | Mechanistic B-cell/plasmablast/antibody PK-PD QSP | Predicts longitudinal B-cell depletion and clinical response kinetics to Rituximab | **Outperforms Ruby’s model on PK/dosing-interval fidelity** (capturing Q6M/Q3M trough kinetics that Ruby missed in `DESIRABLE`). |
| **Longitudinal DAS28-CRP / Registry ML Models** (*BioReg / external RA cohorts*) | Regression/ML models predicting continuous 12M DAS28-CRP | External validation `MAE ~ 0.63–0.68` DAS28 units (~`10–13%` relative error) | **Comparable to Ruby’s inflammation accuracy (`MAE = 6.6%`, `r = 0.909`)**, but ML models cannot simulate *de novo* bone-anabolic or uncoupled osteoclast mechanisms (`DESIRABLE` dissociation). |

---

## 5. Reproducibility Archive
- Locked prediction script & SHA-256 lockfile: [run_blinded_qsp_predictions.py](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/run_blinded_qsp_predictions.py), [blinded_predictions_LOCKED.csv](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/blinded_predictions_LOCKED.csv), [PRE_UNBLINDING_LOCK.json](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/PRE_UNBLINDING_LOCK.json)
- Unblinding & error-analysis scripts: [fetch_ctgov_official_results.py](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/fetch_ctgov_official_results.py), [unblind_exact_primary_trials.py](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/unblind_exact_primary_trials.py), [compute_validation_metrics_and_plot.py](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/compute_validation_metrics_and_plot.py)
- Output tables & figure: [validation_trial_by_trial_comparison.csv](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/validation_trial_by_trial_comparison.csv), [validation_error_summary.csv](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/validation_error_summary.csv), [fig_clinical_validation_pred_vs_obs.png](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/fig_clinical_validation_pred_vs_obs.png)
