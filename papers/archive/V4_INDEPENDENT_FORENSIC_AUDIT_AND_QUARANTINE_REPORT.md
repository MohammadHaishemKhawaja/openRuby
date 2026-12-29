# Independent Forensic Audit of the `v4` Research Pipeline & Permanent Workspace-Wide Clinical Trial Quarantine Report

**Date:** December 28, 2026 *(Updated with `C-EARLY`/`C-OPERA` Identifier Reconciliation & Full Outcome-to-Source Audit)*  
**Scope:** Full independent audit of `v4_validated_pipeline/` and [OpenRuby3.md](file:///e:/workFolder6/research6_first_principles_ra/OpenRuby3.md), root-cause investigation of `MOBILITY` (`NCT01061736`) and `ORAL Scan` (`NCT00847613`) leakage, resolution of the **`C-OPERA` (`NCT01451203`) / `C-EARLY` (`NCT01519791`)** trial-identifier & baseline mismatch, complete historical NCT identifier reconciliation across the entire workspace, independent primary-source reconciliation of every clinical outcome and timepoint, verification of citations, ODE equations, parameter provenance, docking, and regression tests, plus enforcement of a permanent workspace-wide quarantine registry.

**Preservation & Gate Enforcement Status:**
- **Preserved `v4` Failure Record (100% Untouched):** [v4_mechanistic_pkpd_qsp.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/v4_mechanistic_pkpd_qsp.py) (`SHA-256 = c113119b...`), [v4_blinded_holdout_predictions_LOCKED.csv](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/v4_blinded_holdout_predictions_LOCKED.csv) (`SHA-256 = ccb32dba...`), [V4_EXTERNAL_HOLDOUT_LOCK.json](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/V4_EXTERNAL_HOLDOUT_LOCK.json), and [V4_VALIDATION_GATE_STATUS.json](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/V4_VALIDATION_GATE_STATUS.json) remain completely unmodified.
- **Original Acceptance Criteria Enforced Without Modification:** `DAS28 Inflam <= 16.0%`, `Bone Erosion <= 18.0%`, `Cartilage/JSN <= 18.0%`, `DAS28 < 2.6 Remission <= 16.0%`.
- **Candidate Discovery Gate:** **`DISCOVERY_UNLOCKED = False`** (strictly locked; calling `assert_discovery_unlocked()` raises `PermissionError`).
- **Permanent Quarantine Registry:** **170 historical NCT IDs** (**`14`** Tier-1 outcome-unblinded Phase 3 RA trials — explicitly quarantining **both `NCT01519791` [`C-EARLY`] and `NCT01451203` [`C-OPERA`]** — + **`156`** Tier-2 metadata/literature-accessed trials) + `6` non-NCT literature cohorts permanently barred in [PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json) and enforced dynamically by [v4_governance_guard.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/v4_governance_guard.py).

---

## 1. Root-Cause Investigation: Why `MOBILITY` & `ORAL Scan` Were Misclassified as "Unseen Holdouts"

1. **Exact Chronological Evidence (Workspace Timestamps):**
   - **`2026-12-28 02:17:24 – 02:18:10 AM`:** The independent audit pipeline in `audit_and_revision/` (`lock_untouched_predictions.py`, `fetch_untouched_trials.py`) unblinded, fetched official ClinicalTrials.gov v2 `resultsSection` tables (`untouched_ctgov_raw.json`), fetched PubMed abstracts (`untouched_pubmed_raw.json`), and quantitatively scored **five Phase 3 RA trials**:
     - `NCT01061736` (**MOBILITY** — Sarilumab 150 & 200 mg)
     - `NCT00847613` (**ORAL Scan** — Tofacitinib 5 mg BID)
     - `NCT00152386` (**RAPID 1** — Certolizumab pegol)
     - `NCT02629159` (**SELECT-COMPARE** — Upadacitinib & Adalimumab)
     - `NCT00264550` (**GO-FORWARD** — Golimumab)
   - **`2026-12-28 02:59:12 – 03:12:16 AM` (41–54 minutes later):** `v4_validated_pipeline/` was built with a **static, manually typed 5-trial `CONTAMINATED_TRIALS_BLACKLIST`** in `v4_governance_guard.py` listing **only** the 5 `clinical_validation/` trials (`LITHE`, `RA-BEAM`, `AIM`, `DESIRABLE`, `IMAGE`). It **never scanned `audit_and_revision/`** (or `research2/`, `research3/`, `research/ra-review/`).
   - Consequently, `discover_unseen_holdout_metadata.py` and `create_pre_unblinding_lock()` allowed **`NCT01061736` (`MOBILITY`)** and **`NCT00847613` (`ORAL Scan`)** straight into `V4_EXTERNAL_HOLDOUT_LOCK.json`, where they were falsely declared *"never-previously-unblinded Phase 3 RA trials"* (`step1_lock_v4_blinded_holdout.py` L4, `OpenRuby3.md` L22).
2. **Active Future-Leakage Trap Caught in `OpenRuby3.md` Line 184:**
   - Even after `v4` completed, `v4_governance_guard.py` only added the 5 `v4` trials (total 10), **leaving `RAPID 1` (`NCT00152386`), `SELECT-COMPARE` (`NCT02629159`), and `GO-FORWARD` (`NCT00264550`) completely unquarantined**.
   - `OpenRuby3.md` Line 184 explicitly recommended **`GO-FORWARD`, `RAPID 1`, and `SELECT-COMPARE`** as a *"brand-new third unseen Phase 3 cohort"* for `v5`—which would have caused a **third round of data leakage**. Our workspace-wide quarantine registry and dynamic scanner (`test_L6`–`test_L9`) permanently close this loophole.

---

## 2. Critical Identifier & Baseline Chimera Discovered: `C-EARLY` (`NCT01519791`) Mislabeled as `C-OPERA` (`NCT01451203`)

Independent live verification against ClinicalTrials.gov v2 XML and PubMed Central full-text XML revealed a **severe trial-identity conflation** in `v4` (`step1_lock_v4_blinded_holdout.py`, `V4_EXTERNAL_HOLDOUT_LOCK.json`, `extract_exact_holdout_numbers.py`, `step3_score_v4_single_shot_validation.py`, and `OpenRuby3.md`):

| Attribute | **`NCT01519791` — Actual Study: `C-EARLY`** | **`NCT01451203` — Actual Study: `C-OPERA`** | **What `v4` Actually Did (Chimera Error)** |
| :--- | :--- | :--- | :--- |
| **Official Acronym / Protocol** | **`C-early`** (`RA0055 Period 1`) | **`C-OPERA`** (`CDP870-275-11-001`) | Labeled `NCT01519791` as `"C-OPERA"` across lock, predictions, scoring, and manuscript |
| **Primary Publication** | Emery et al., *Ann Rheum Dis* 2017 (`PMID: 27165179`, `PMC5264210`) | Atsumi et al., *Ann Rheum Dis* 2016 (`PMID: 26139005`; 2-yr `PMID: 28153828`) | `OpenRuby3.md` cited Atsumi 2016 (`PMID: 26139005`); `v4_holdout_full_official_extract.json` fetched `C-OPERA` abstracts (`PMID: 31957303`, `28153828`) |
| **Enrollment & Randomization** | `N = 880` (`3:1` CZP+MTX `655` vs PBO+MTX `213` FAS) | `N = 319` (`1:1` CZP+MTX `159` vs PBO+MTX `157` Japanese) | Scored CT.gov `NCT01519791` (`655` vs `213`) |
| **Baseline `DAS28(ESR)`** | **`6.70 (SD 0.89)`** CZP+MTX; `6.80 (SD 0.91)` PBO+MTX (`PMC5264210` Table 1–2) | **`5.4`** CZP+MTX; `5.5` PBO+MTX (`PMID: 26139005`) | **`step1` L56 set `bl_das28 = 5.6`** (borrowed from `C-OPERA`, **`1.1` units too low for `C-EARLY`!**), inflating blinded remission prediction (`56.8%`) |
| **W52 `DAS28(ESR)` Change & % Drop** | `-3.615` (`6.70 -> 3.11`) = **`54.0%` drop** | Not posted on CT.gov | **`step3` L49 divided `C-EARLY` `-3.615` by `5.6` (`C-OPERA` BL) = `64.6%`** (`+10.6%` denominator artifact!) |
| **W52 Structural Progression** | mTSS `0.2 vs 1.8` (`88.9%`), Erosion `0.1 vs 1.1` (**`90.9%`**), JSN `0.1 vs 0.7` (**`85.7%`**) | mTSS `0.36 vs 1.58` (**`77.2%`**); sub-scores not posted on CT.gov | Scored `C-EARLY` CT.gov sub-scores (`90.9%`, `85.7%`) |
| **W52 `DAS28(ESR) < 2.6` Remission** | Point W52: **`42.6%`** vs `26.8%` PBO (Primary sustained W40&W52 `sREM`: **`28.9%`** vs `15.0%`) | Point W52: **`57.2%`** vs `36.9%` PBO (W24: `52.8%` vs `30.6%`) | Scored `C-EARLY` secondary W52 point remission (`42.6%`) |

**Governance Consequence:** Because outcomes, abstracts, and baseline parameters of **both** `NCT01519791` (`C-EARLY`) and `NCT01451203` (`C-OPERA`) were accessed and unblinded, **both trials are permanently quarantined as Tier-1 outcome-unblinded trials** (`test_L9`).

---

## 3. Independent Outcome-by-Outcome Reconciliation Across Every Trial, Endpoint & Timepoint

Every clinical outcome in `v4` (`step3_score_v4_single_shot_validation.py`), `C-OPERA`, Cohort A (`verify_v4_calibration_scale.py`), and Cohort A2 (`audit_and_revision`) was reconciled live against **ClinicalTrials.gov v2 XML**, **PubMed Central full-text XML (`PMC5264210`, `PMC2770104`)**, and **openFDA Prescribing Information (`Humira`, `Kevzara`, `Xeljanz`)**:

### 3.1 `v4` Holdout Trials + Conflated `C-OPERA` (Complete Primary-Source Audit)

| NCT ID | True Trial & Arm | Endpoint | `step3` Scored Value | Reconciled True Primary Value & Exact Timepoint | Primary Source Verified | Audit Discrepancy / Violation |
| :--- | :--- | :--- | :---: | :---: | :--- | :--- |
| `NCT00195702` | **DE019** (Humira RA-III; ADA 40 mg Q2W + MTX, `N=619`) | Inflam (W52) | `44.0%` | **Not on CT.gov** (CT.gov has zero DAS28 tables; W52 ACR20 `59%`, ACR70 `23%`) | CT.gov + `PMID: 15146409` | Hardcoded outside JSON extract (`~ -2.8 / 6.3` undocumented) |
| `NCT00195702` | **DE019** | Erosion (W52) | `96.3%` | **`100.0%`** (`0.0 vs 1.6`, p<0.001) | **Humira FDA Label Table 6** | **Endpoint substitution:** scored composite mTSS (`0.1 vs 2.7 = 96.3%`) instead of pre-registered Erosion (`-3.7%` error shaved) |
| `NCT00195702` | **DE019** | JSN (W52) | `90.0%` | **`90.0%`** (`0.1 vs 1.0`, p=0.002) | **Humira FDA Label Table 6** | Verified exact (W52) |
| `NCT00195702` | **DE019** | Remission (W52) | `23.0%` | **Not on CT.gov** (`23%` in Keystone 2004 is **W52 ACR70**, not DAS28<2.6!) | CT.gov + `PMID: 15146409` | Unverified hardcoded number outside JSON extract; coincides with W52 ACR70 (`23%`) |
| `NCT01519791` | **C-EARLY** *(mislabeled "C-OPERA" in v4)* (CZP 200 mg Q2W + MTX, `N=880`) | Inflam (W52) | `64.6%` | **`54.0%`** (W52 `DAS28-ESR` CFB `-3.615` / true BL **`6.70`**) | CT.gov + **`PMC5264210` Table 1–2** | **Major ID & denominator error:** divided `C-EARLY` `-3.615` by `5.6` (`C-OPERA` BL) = `64.6%` (`+10.6%` fabrication); `step1` also simulated wrong BL `5.6` |
| `NCT01519791` | **C-EARLY** | Erosion (W52) | `90.9%` | **`90.9%`** (`0.1 vs 1.1`, W52) | CT.gov `NCT01519791` | Verified exact (W52), under corrected trial ID `C-EARLY` |
| `NCT01519791` | **C-EARLY** | JSN (W52) | `85.7%` | **`85.7%`** (`0.1 vs 0.7`, W52) | CT.gov `NCT01519791` | Verified exact (W52), under corrected trial ID `C-EARLY` |
| `NCT01519791` | **C-EARLY** | Remission (W52) | `42.6%` | Secondary W52 point `DAS28-ESR < 2.6` = **`42.6%`** (vs `26.8%` PBO); **Primary** sustained W40&W52 `sREM` = **`28.9%`** (vs `15.0%`) | CT.gov + `PMC5264210` | Point W52 matches `42.6%`, but `step1` simulated BL `5.6` instead of `6.70`, distorting `pred = 56.8%`; primary `sREM = 28.9%` |
| `NCT01451203` | **C-OPERA** *(true C-OPERA; CZP 200 mg Q2W + MTX, `N=319`)* | All W52 endpoints | *(conflated)* | BL `DAS28-ESR` `5.4/5.5`; W52 mTSS `0.36 vs 1.58` (**`77.2%`**); W52 `DAS28-ESR < 2.6` = **`57.2%`** (vs `36.9%` PBO; W24 `52.8%`) | CT.gov `NCT01451203` + `PMID: 26139005` | Conflated with `C-EARLY` (`NCT01519791`) in `v4` naming, PubMed extract, and baseline `5.6`; **permanently Tier-1 quarantined** |
| `NCT01061736` | **MOBILITY** *(LEAKED from `audit_and_revision`)* (Sarilumab 200 mg Q2W + MTX, `N=1675`) | Inflam / Erosion / JSN / Remission | `46.7%` / `91.0%` / `84.8%` / `34.1%` | **W52 Erosion = `96.6%`** (`0.05 vs 1.46`); **W52 JSN = `84.8%`** (`0.20 vs 1.32`); **W52 mTSS = `91.0%`** (`0.25 vs 2.78`); **W24 `DAS28-CRP < 2.6` = `34.1%`** (vs `10.1%` PBO) | CT.gov + **Kevzara FDA Label Table 4 & 6** + `PMID: 25733246` | **Leaked trial + 2 violations:** scored mTSS (`91.0%`) for Erosion (`96.6%`, `-5.6%` err shaved); paired **W24** remission (`34.1%`) with **W52** prediction |
| `NCT00847613` | **ORAL Scan** *(LEAKED from `audit_and_revision`)* (Tofacitinib 5 mg BID + MTX, `N=800`) | Inflam / Erosion / JSN / Remission | `36.2%` / `74.5%` / `74.5%` / `7.2%` | **M6 `DAS28-3(CRP)`** `5.22 -> 3.33` = **`36.2%`** (M6 `DAS28-3(CRP) < 2.6` = **`23.0%`**); **M6 `DAS28-4(ESR)`** `6.34 -> 4.34` = **`31.5%`** (M6 `DAS28-4(ESR) < 2.6` = **`7.17%`**); **M6 mTSS** = `0.12 vs 0.47` (**`74.5%`**, p=0.0792 NS; sub-scores not posted) | CT.gov + **Xeljanz FDA Label Table 13** + `PMID: 23348607` | **Leaked trial + 2 violations:** substituted composite mTSS (`74.5%`) for BOTH Erosion and JSN; mixed `DAS28-3(CRP)` (`36.2%`) for inflam with `DAS28-4(ESR)` (`7.2%`) for remission |
| `NCT00122382` | **AGREE** (Abatacept 10 mg/kg IV Q4W + MTX, `N=1052`) | Inflam / Erosion / JSN / Remission (M12) | `51.1%` / `43.8%` / `23.5%` / `41.4%` | **M12 `DAS28-CRP` CFB `-3.22` / BL `6.3` = `51.1%`**; **M12 Erosion** `0.50 vs 0.89` = **`43.8%`**; **M12 JSN** `0.13 vs 0.17` = **`23.5%`**; **M12 `DAS28-CRP < 2.6`** `106/256` = **`41.4%`** (vs `59/253 = 23.3%` PBO) | CT.gov `NCT00122382` + **`PMC2770104`** (`PMID: 19124524`) | **100% verified exact** across all 4 endpoints & M12 timepoint |

### 3.2 Cohort A Calibration (`verify_v4_calibration_scale.py`) & Remaining Cohort A2 (`audit_and_revision`) Timepoint/ID Verification
- **All 8 remaining Tier-1 NCT IDs verified exact against ClinicalTrials.gov v2:** `NCT00106535` (`LITHE`, `WA17823`, N=1196), `NCT01710358` (`RA-BEAM`, `13978`, N=1307), `NCT00048568` (`AIM`, `IM101-102`, N=1250), `NCT01973569` (`DESIRABLE`, `AMG162-D-J301`, N=679), `NCT00299104` (`IMAGE`, `U3373g`, N=755), `NCT00152386` (`RAPID 1`, `C87027`, N=950, `hasResults=False`), `NCT02629159` (`SELECT-COMPARE`, `M14-465`, N=1629), and `NCT00264550` (`GO-FORWARD`, `CR006343`, N=444).
- **Calibration timepoint mismatch found in `verify_v4_calibration_scale.py` L34 (`RA-BEAM`):** Paired **Week 12** `DAS28-hsCRP` reduction (`-2.27 / 5.8 = 39.1%`, CT.gov W12) with **Week 24** (`168 d`) JSN (`0.10 vs 0.27 = 63.0%`) and Erosion (`67.9%`), and retained `obs_rem = 34.0%` (not on CT.gov; W24 Boolean remission = `12.1%`).

---

## 4. Impact of Leakage Removal & Primary-Source Reconciliation on `v4` Verdict (`2 / 4 FAIL` to `3 / 4 FAIL`)

Stripping out the 2 leaked trials leaves **3 genuinely unseen trials (`DE019`, `C-EARLY`, `AGREE`)** — and note that `C-EARLY`'s locked prediction itself was generated using the wrong `C-OPERA` baseline (`5.6` instead of `6.70`). Under the **unmodified pre-registered acceptance thresholds**, `v4` fails **at least `2 / 4` gates** (and **`3 / 4` gates** against `C-EARLY`'s primary sustained remission endpoint):

| Endpoint (`Pre-Reg Max MAE Gate`) | Reported All 5 (incl. Leaked `MOBILITY` + `ORAL Scan`) | **Truly Unseen 3 (`DE019`, `C-EARLY`, `AGREE`) — Reconciled W52 Point** | **Truly Unseen 3 — w/ `C-EARLY` Primary `sREM` (`28.9%`)** | Audit Finding |
| :--- | :---: | :---: | :---: | :--- |
| **DAS28 Inflammation (`<= 16.0%`)** | `7.1%` (`r = 0.694`) — PASS | **`2.9%`** (`r = +0.416`) — **PASS** *(caveat: DE019 `44%` not on CT.gov)* | **`2.9%`** (`r = +0.416`) — **PASS** | Correcting `C-EARLY` BL `5.6 -> 6.70` drops `obs` from `64.6%` to `54.0%` (`err = +0.3%` vs `-10.3%`), but `DE019` has no CT.gov DAS28 table. |
| **Bone Erosion Inhib (`<= 18.0%`)** | `21.1%` (`r = 0.696`) — **FAIL** | **`22.3%`** (`r = +0.952`) — **FAIL** | **`22.3%`** (`r = +0.952`) — **FAIL** | Fails gate decisively (`DE019` true FDA Erosion `100.0%` increases error from `-29.1%` to `-32.8%`). |
| **Cartilage / JSN Inhib (`<= 18.0%`)** | `17.8%` (`r = 0.510`) — PASS *(by 0.2%!)* | **`22.2%`** (`r = +0.982`) — **FAIL** | **`22.2%`** (`r = +0.982`) — **FAIL** | **Leaked `MOBILITY` (`-5.2%` err) falsely rescued JSN from `22.2%` FAIL to `17.8%` PASS!** |
| **DAS28 < 2.6 Remission (`<= 16.0%`)** | `13.1%` (`r = 0.656`) — PASS | **`15.0%`** (`r = +0.198`) — PASS *(borderline; `C-EARLY` wrong BL `5.6`)* | **`19.6%`** (`r = -0.550`) — **FAIL** | Correlation collapses (`r = +0.198` on W52 point; `r = -0.550` and **FAIL** on `C-EARLY` primary `sREM`). |

---

## 5. Complete Historical Clinical Trial Reconciliation & Permanent Quarantine Registry

Full machine-readable ledger: [PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.csv](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.csv) & [PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json) (**170 unique NCT IDs** = **`14` Tier-1** + **`156` Tier-2**, plus **6 non-NCT literature cohorts**).

### Tier 1 — All 14 Outcome-Unblinded Phase 3 RA Validation Trials (Permanently Barred)

| NCT ID | Verified Trial Name | Drug / Regimen | Original Cohort & Leakage / Conflation Status | First Workspace Access (Local Time) |
| :--- | :--- | :--- | :--- | :--- |
| `NCT00048568` | **AIM** (`IM101-102`) | Abatacept 10 mg/kg + MTX | Cohort A (`clinical_validation/`, v2/v3) | `2026-12-27 20:35:16` (`ra-review` / `clinical_validation`) |
| `NCT01973569` | **DESIRABLE** (`AMG162-D-J301`) | Denosumab 60 mg Q6M/Q3M | Cohort A (`clinical_validation/`, v2/v3) | `2026-12-27 20:35:18` (`ra-review` / `clinical_validation`) |
| `NCT00299104` | **IMAGE** (`U3373g`) | Rituximab 2×1000 mg + MTX | Cohort A (`clinical_validation/`, v2/v3) | `2026-12-28 01:59:32` (`clinical_validation/`) |
| `NCT01710358` | **RA-BEAM** (`13978`) | Baricitinib 4 mg / ADA + MTX | Cohort A (`clinical_validation/`, v2/v3) | `2026-12-28 01:59:32` (`clinical_validation/`) |
| `NCT00106535` | **LITHE** (`WA17823`) | Tocilizumab 8 mg/kg + MTX | Cohort A (`clinical_validation/`, v2/v3) | `2026-12-28 02:00:10` (`clinical_validation/`) |
| `NCT01061736` | **MOBILITY** (`EFC11072`) | Sarilumab 150/200 mg + MTX | **Cohort A2 (`audit_and_revision/`) — LEAKED INTO v4** | `2026-12-28 02:17:24` (`audit_and_revision/`) |
| `NCT00847613` | **ORAL Scan** (`A3921044`) | Tofacitinib 5/10 mg BID + MTX | **Cohort A2 (`audit_and_revision/`) — LEAKED INTO v4** | `2026-12-28 02:17:24` (`audit_and_revision/`) |
| `NCT00152386` | **RAPID 1** (`C87027`) | Certolizumab 200 mg + MTX | **Cohort A2 (`audit_and_revision/`) — MISSING FROM v4 GUARD** | `2026-12-28 02:17:24` (`audit_and_revision/`) |
| `NCT02629159` | **SELECT-COMPARE** (`M14-465`) | Upadacitinib 15 mg / ADA + MTX | **Cohort A2 (`audit_and_revision/`) — MISSING FROM v4 GUARD** | `2026-12-28 02:17:24` (`audit_and_revision/`) |
| `NCT00264550` | **GO-FORWARD** (`CR006343`) | Golimumab 50 mg Q4W + MTX | **Cohort A2 (`audit_and_revision/`) — MISSING FROM v4 GUARD** | `2026-12-28 02:17:24` (`audit_and_revision/`) |
| `NCT01519791` | **C-EARLY** (`RA0055 Period 1`) | Certolizumab 200 mg + MTX | **Cohort B (`v4_validated_pipeline/`) — MISLABELED AS "C-OPERA"** | `2026-12-28 03:02:52` (`v4_validated_pipeline/`) |
| `NCT01451203` | **C-OPERA** (`CDP870-275-11-001`) | Certolizumab 200 mg + MTX | **Cohort B-Conflated & Audit-Unblinded (BOTH C-EARLY & C-OPERA QUARANTINED)** | `2026-12-28 03:13:08` (`v4_holdout_full_official_extract.json`) |
| `NCT00122382` | **AGREE** (`IM101-023`) | Abatacept 10 mg/kg + MTX | Cohort B (`v4_validated_pipeline/`, genuinely unseen) | `2026-12-28 03:02:52` (`v4_validated_pipeline/`) |
| `NCT00195702` | **DE019** (`DE019` / RA-III) | Adalimumab 40 mg Q2W + MTX | Cohort B (`v4_validated_pipeline/`, genuinely unseen) | `2026-12-28 03:09:18` (`v4_validated_pipeline/`) |

- **Tier 2 (156 Additional Workspace-Accessed NCT IDs Permanently Quarantined):** Includes `NCT01604343` (fetched in `v4` metadata), 6 trials in `research2/3/5` (`NCT03239080`, `NCT00533377`, `NCT03972709`, `NCT01124006`, `NCT00813813`, `NCT01182337`), and 149 registry/literature NCTs across `research/ra-review/`, plus 6 non-NCT cohorts (`DRIVE` `PMID:26585988`, `Cohen 2008` `PMID:18438830`, `So et al. 2021` `PMID:33811034`, `Mochizuki/Kobayakawa` Romosozumab, `Cambridge 2006` Rituximab, `POET`/`ARCTIC REWIND`).

---

## 6. Verification of Citations, Mathematical Equations, Parameter Provenance, Docking & Regression Tests

1. **Citations (Live NCBI PubMed Audit):** All 11 PMIDs in [OpenRuby3.md](file:///e:/workFolder6/research6_first_principles_ra/OpenRuby3.md) (`11120755`, `15146409`, `19124524`, `19499576`, `23348607`, `25733246`, `26139005`, `27935476`, `30793301`, `33636130`, `36331874`) resolve to valid PubMed papers, **HOWEVER `PMID: 26139005` (Atsumi 2016) is `C-OPERA` (`NCT01451203`), NOT `NCT01519791` (`C-EARLY`, Emery 2017 `PMID: 27165179`)!** Meanwhile [extract_exact_holdout_numbers.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/extract_exact_holdout_numbers.py) pulled secondary post-hoc abstracts (`PMID: 31957303`, `27600829`, `21885491`, and `0` hits for `ORAL Scan`).
2. **Denosumab `Kd` Calibration vs. `test_P5` Contradiction (MAJOR):**
   - [verify_v4_calibration_scale.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/verify_v4_calibration_scale.py) (L43) uses `Kd_nM = 0.05 nM, eta_oc_diff = 0.62`, giving Day-179 trough occupancy `0.902` and only **`+1.9%` Q3M-vs-Q6M separation** (`35.4%` vs `33.5%`, failing to reproduce observed `DESIRABLE` `77.6%` vs `48.0%`), plus hardcodes `+ 5.0` on Denosumab inflammation (`L58`).
   - [test_pipeline_regression.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/tests/test_pipeline_regression.py) (`test_P5`) silently swapped in **`Kd_nM = 1.5 nM` (`30x` weaker) and `eta_oc_diff = 0.90`** to manufacture `+36.7%` separation (`71.0%` vs `34.2%`).
3. **Post-Hoc `bg_mtx_drop` Disconnected from ODEs & Zero Placebo Remission:** `placebo_bg_inflam_drop` (`0.20`/`0.30`) is applied only post-hoc to `das28_end` (L338–340), never entering `I(t)`, `E(t)`, or `J(t)`, producing `pred_pbo_remission_pct = 0.0%` on all 5 trials (vs. real `26.8%` in `C-EARLY` and `23.3%` in `AGREE`).
4. **Biophysical & Docking Gaps:** `m_pd ~ N(0.72, 0.26)` silently caps mean max occupancy at `0.72`; passive `1:1` mAb synovial partitioning ignores IgG endothelial sieving ($K_p \approx 0.15\text{–}0.35$); linear `(0.15 + 0.85 * I_p)` osteoclast drive under-predicts anti-TNF/anti-IL-6R `91%–100%` focal erosion arrest. [v4_rigorous_docking.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/v4_rigorous_docking.py) lacks pH 7.4 ligand protonation, omits sidechain polar `HD` on `Lys/Arg/Asn/Gln/Trp/His`, places `Ser/Thr/Tyr` `HG` at collinear `180°`, and uses element-only Hungarian RMSD instead of graph-isomorphic RMSD.
5. **Gate-File Reproducibility Drift:** `step3_score_v4_single_shot_validation.py` L132 writes `"regression_test_count": 22`, whereas live `V4_VALIDATION_GATE_STATUS.json` contains `"regression_test_count": 25`.

---

## 7. Remediation Applied & Regression Verification

1. **Permanent Quarantine Updated & Enforced:** Updated [PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json) & [.csv](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.csv) (mirrored in `audit_and_revision/`) to correct `NCT01519791` → **`C-EARLY`** and promote `NCT01451203` → **`C-OPERA`** as Tier-1 (**`14` Tier-1 + `156` Tier-2 = `170` NCT IDs** + `6` non-NCT cohorts). Upgraded [v4_governance_guard.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/v4_governance_guard.py) and [discover_unseen_holdout_metadata.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/discover_unseen_holdout_metadata.py) with the full registry + live dynamic workspace scanner.
2. **Regression Suite Expanded to 28 Tests:** Upgraded [test_pipeline_regression.py](file:///e:/workFolder6/research6_first_principles_ra/v4_validated_pipeline/tests/test_pipeline_regression.py) (`test_L6` asserts all 14 Tier-1 & >=170 registry NCTs; `test_L7` blocks all 5 `audit_and_revision` trials; `test_L8` verifies dynamic detection of all 14 Tier-1 trials; `test_L9` explicitly asserts corrected identities and quarantine of **both `NCT01519791` [`C-EARLY`] and `NCT01451203` [`C-OPERA`]**).
3. **Preserved Failures & Discovery Strictly Locked:** Zero modifications to `v4_mechanistic_pkpd_qsp.py`, `v4_blinded_holdout_predictions_LOCKED.csv`, `V4_EXTERNAL_HOLDOUT_LOCK.json`, or `V4_VALIDATION_GATE_STATUS.json`. Candidate discovery remains **permanently locked (`DISCOVERY_UNLOCKED = False`)**.
