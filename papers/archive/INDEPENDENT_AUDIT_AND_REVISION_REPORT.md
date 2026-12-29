# Independent Audit, Model Correction, and Untouched Clinical Validation of OpenRubyPaper 1 & 2

**Date:** December 28, 2026  
**Scope:** End-to-end independent audit of `OpenRubyPaper1.md`, `OpenRubyPaper2.md`, molecular docking (`vina_docking/`), QSP simulation (`simulation/`), and clinical validation (`clinical_validation/`) in `e:\workFolder6\research6_first_principles_ra\`.  
**Preservation Guarantee:** All original manuscripts, scripts, CSV outputs, docking poses, figures, and SHA-256 lockfiles were preserved **100% unmodified** in their original directories. All audit scripts, revised simulations, cryptographic locks, and untouched external validation datasets reside in `audit_and_revision/`.

---

## 1. Executive Summary of Material Findings

This audit focuses strictly on **substantive scientific, mathematical, pharmacological, biophysical, and methodological errors** affecting the conclusions of `OpenRubyPaper1` and `OpenRubyPaper2`:

1. **Overstated Molecular Selectivity (Core Medicinal Chemistry Artifact):** In [dock_with_real_vina.py](file:///e:/workFolder6/research6_first_principles_ra/dock_with_real_vina.py), every ligand was exported as a **single frozen conformer (`TORSDOF 0`, `BRANCH = 0`)**—disabling AutoDock Vina's rotatable-bond entropic penalty (`23–29%` affinity inflation)—and every receptor was stripped of **all polar hydrogens (`HD = 0`)** with every protein nitrogen mistyped as an H-bond acceptor (`NA`, `N = 0`), eliminating all kinase hinge H-bond donors. Re-docking with proper Meeko flexible torsion trees (`TORSDOF 4–5`), physiological pH 7.4 protonation, and receptor polar hydrogens (`HD = 201–282`) **completely collapses `NVX-PIM2-02`'s claimed `10.6x–20x` `PIM1`-sparing selectivity to `1.2x` (`PIM2/PIM1`), `1.5x` (`CDK8/PIM1`), and `1.3x` (`CDK8/CDK9`)** (`0.8x` neutral — binding cardiotoxic `PIM1` slightly tighter than `PIM2`).
2. **Material Citation & Abstract-Interpretation Errors (6 Verified Deficiencies):** Live NCBI PubMed verification across all 45 cited PMIDs exposed a **wrong/hallucinated PMID (`PMID: 18438843`)** used across both papers and the QSP provenance ledger for Denosumab/osteomorph rebound (actual `18438843` is Morgan et al. on HLA-DRB1 genetics; real Cohen 2008 is `PMID: 18438830`, real osteomorphs is McDonald et al. *Cell* 2021 `PMID: 33636130`), **fabricated author names** (`PMID: 30793301` is *Amirhosseini et al.*, not *Yamada et al.*), a **misread chemical-stability sentence** (`PMID: 24357414` reported `>=1 month` *solution stability* and *prolonged plasma circulation* of a PEGylated peptide, NOT `>=1 month` bone retention or reduced systemic exposure), and a **sign-inverted citation** (`PMID: 26064888`, *Yin et al. 2015*, found `Pim-2` overexpression was *anti-inflammatory*, contradicting `OpenRubyPaper2`).
3. **Clinical Validation Data Leakage, Leverage Artifacts, and Endpoint Mismatches:** Including pre-calibrated Denosumab (`DESIRABLE`, `denos_oc = 0.86` already calibrated into `run_fp_qsp_simulation.py`) created a single zero-inflammation leverage point that inflated Pearson $r$. **Excluding `DESIRABLE` collapses Inflammation $r$ from `+0.909` to `-0.429`, Remission $r$ from `+0.071` to `-0.569`, and raises Cartilage/JSN MAE to `36.7%`.** Additionally, `RA-BEAM` mixed W12 DAS28, W24 radiographic, and W52 **Boolean** remission (`15.6%`) against W52 **DAS28 < 2.6** in `LITHE`/`AIM`/`IMAGE`, while `DESIRABLE` mixed **incremental** remission (`0.0%`) and guessed `5.0%` inflammation drift against **total unadjusted** active-arm values in the other 4 trials.
4. **Mathematical & PK Bugs Rigging Paper 1 vs. Paper 2 Comparisons:** In [run_fp_qsp_simulation.py](file:///e:/workFolder6/research6_first_principles_ra/simulation/run_fp_qsp_simulation.py), `D_local` was hard-clipped at `2.5`, shielding `NVX-CDK8-BP01` (unclipped steady-state `7.20` Base / `4.00` Worst → both clipped to `2.50`, **`Hill_occ = 0.820` unchanged!**) from the `1.8x` worst-case clearance penalty while fully penalizing `NVX-PIM2-02` (`0.732 → 0.602`). `local_to_sys_safety_ratio` was hardcoded as `1 / sys_leak`, ignoring clearance rates and worst-case multipliers (`8.3x` printed identically in Base and Worst-Case). Baseline `P(t)` was non-stationary (`I` drifted `-15%` untreated), and Base vs. Worst-Case used unpaired random seeds (`42` vs. `142`).
5. **Unsupported Biological Assumptions:** `NVX-CDK8-BP01` (CDK8 monotherapy) was assigned `pim2_p_kill = 0.65` (higher than `NVX-PIM2-02` `0.62`) despite zero experimental evidence that CDK8 inhibition kills `CD20-` long-lived plasma cells. Moreover, `NVX-CDK8-BP01` as drawn in Paper 1 uses a **non-cleavable alkyl-amide bisphosphonate linker** (`TPSA > 210 Å²`, `cLogP < 0`, tetra-anionic at pH 7.4), which is cell-impermeable and electrostatically excluded from negatively charged avascular hyaline cartilage.
6. **Revised Model & True Blinded Evaluation on 5 Completely Untouched Phase 3 RCTs (7 Arms, Zero Retroactive Tuning):** After fixing baseline stationarity, cooperative Hill cartilage catabolism ($n_C = 3.0, K_{I,C} = 0.78$), continuous DAS28 clinical remission, homeostatic bone balance, and multi-dose FDA-label PK ($t_{1/2}$, $\tau$), we cryptographically locked the revised simulator (`SHA-256 = dd5786bd...`) and predictions (`SHA-256 = 7a3bf522...`) **before** fetching `RAPID 1`, `SELECT-COMPARE` (Upadacitinib & Adalimumab), `MOBILITY` (Sarilumab 200 mg & 150 mg), `ORAL Scan` (Tofacitinib 5 mg BID), and `GO-FORWARD` (Golimumab 50 mg Q4W). With **zero retroactive tuning**, `DAS28-CRP < 2.6` remission MAE fell from `27.5%` (original ex-Denosumab) to **`6.5%`** ($\rho = 0.771$) and W52 mTSS rank ordering reached **$r = 0.990, \rho = 1.000$** (including the Sarilumab 200 mg > 150 mg TMDD PK dose-response), while **transparently failing** on four distinct regimes: `DAS28-ESR < 2.6` (`+15.5%` to `+23.0%` over-prediction), W24/W26 radiographic onset lag (`-20.3%` to `-37.6%`), `MOBILITY` Sarilumab 200 mg remission overshoot (`+17.6%`), and `GO-FORWARD` zero-progression placebo (`0/0` undefined). Re-evaluating Paper 1 & 2 candidates in the revised model drops `NVX-CDK8-BP01` (as-drawn non-cleavable) from `4/4 PASS` to **`0/4 PASS`**, and drops redesigned cleavable `NVX-CP-BP01 + NVX-Y1R-03` Worst-Case from `2/4 PASS` (`-0.63%`) to **`0/4 PASS` (`+4.51%`, local:sys AUC ratio `4.1x` failing the `10x` GI safety gate)**.

---

## 2. Audit of Citations & Biological Claims (Live NCBI PubMed Audit)

All 45 unique PMIDs across [OpenRubyPaper1.md](file:///e:/workFolder6/research6_first_principles_ra/OpenRubyPaper1.md), [OpenRubyPaper2.md](file:///e:/workFolder6/research6_first_principles_ra/OpenRubyPaper2.md), and [CLINICAL_VALIDATION_REPORT.md](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/CLINICAL_VALIDATION_REPORT.md) were retrieved live via NCBI E-utilities ([verified_pmids_audit.json](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/verified_pmids_audit.json)).

| Location | Cited PMID / Claim | Actual Live PubMed Record | Material Impact |
| :--- | :--- | :--- | :--- |
| Paper 1 (Sec 1, Ref 16), Paper 2 (Sec 1, Ref 16), `qsp_parameter_provenance.csv` | `PMID: 18438843` cited as *Cohen SB et al., Arthritis Rheum 2008;58:1299–1309* for Denosumab & "severe post-withdrawal osteomorph rebound" | **Morgan AW et al.** (*Arthritis Rheum* 2008;58:1275–1283): *"The shared epitope hypothesis in rheumatoid arthritis..."* (HLA-DRB1 genetics). Real Cohen 2008 is **`PMID: 18438830`**; osteomorph recycling was discovered by **McDonald MM et al.** (*Cell* 2021, **`PMID: 33636130`**). | **Wrong PMID** across both papers and provenance table despite "All Live-Verified" header; conflated Cohen 2008 active Phase 2 trial with McDonald 2021 osteomorph rebound. |
| Paper 1 (Ref 6) | `PMID: 30793301` cited as *Yamada T, Park CS, Burns A, et al.* | **Amirhosseini M, Bernhardsson M, Lång P, et al.** (*J Cell Physiol* 2019;234:16503–16516). | **Fabricated author list** in reference section. |
| Paper 1 (Sec 2.3, 3.3, Ref 13) | `PMID: 24357414` cited as *Bhandari KH, Asghar W, Newa M, et al.* to prove **`>=1 month` local bone residence** (`k_clear_loc = 0.25/mo`) and reduced systemic exposure | **Yang Y, Bhandari KH, Panahifar A, et al.** (*Pharm Res* 2014;31:1146–1157). Abstract actually states: *"sCT-2(PEG-BP) remained stable for at least 1 month"* (**chemical shelf stability**, NOT *in vivo* bone half-life!) and *"prolonged plasma circulation time"* (**increased** systemic circulation, opposite of GI-sparing!). | **Misread primary evidence** directly underpinning Paper 1's core PK retention assumption (`k_clear_loc = 0.25/mo`). |
| Paper 1 (Sec 2.3, 3.3, Ref 14) | `PMID: 28721611` (*Yang Y et al., 2017*) cited for `>=1 month` bone retention (`k_clear_loc = 0.25/mo`) | Rats required **daily subcutaneous injections** of `PTH-PEG-BP` to achieve anabolic bone efficacy. | Contradicts 1-month single-dose depot PK assumption. |
| Paper 2 (Sec 2.1, Ref 3) | `PMID: 26064888` (*Yin G et al., 2015*) cited as supporting `PIM2` inhibition in RA synovium | Abstract states: *"ectopic activation of mTORC1 pathway by the **overexpression of Pim-2** may **disrupt the initiation of inflammatory reactions and maintain synovial homeostasis**."* | **Sign-inverted citation** — Yin et al. reported `PIM2` was *protective/anti-inflammatory* in 4-HNE-stressed RA synovial cells. |
| Paper 1 (Sec 2.1), Paper 2 (Sec 7.1) | `PMID: 42528559` (*Huang YH, 2026*) cited as peer-reviewed safety kill gate for `GPR174` | PubMed `PublicationType`: **`Preprint`** (`medRxiv`). | Unpeer-reviewed preprint presented as peer-reviewed evidence. |

### Unsupported Biological Assumptions Identified
1. **CDK8 Monotherapy Assigned Direct LLPC Killing (`pim2_p_kill = 0.65`):** In [run_fixed_worstcase_benchmark.py](file:///e:/workFolder6/research6_first_principles_ra/simulation/run_fixed_worstcase_benchmark.py) (line 41), `NVX-CDK8-BP01` (no `PIM2` activity claimed for monotherapy!) is given `pim2_p_kill = 0.65`—higher than `NVX-PIM2-02` (`0.62`). None of the cited CDK8 papers (*Akamatsu 2019* `31653719`, *Mikami 2025* `41124283`, *Guo 2019* `31552016`, *Wang 2026* `41770851`) show depletion of `CD20-` long-lived plasma cells; Treg conversion requires antigen/IL-2 stimulation (and CD28 deprivation *in vitro* in Mikami 2025 for epigenetic stability).
2. **Non-Cleavable Polyanionic HMBP Conjugate Cannot Reach Intracellular Nuclear `CDK8`, Synovial T Cells, or Avascular Cartilage:** The drawn structure of `NVX-CDK8-BP01` (`OpenRubyPaper1` Sec 4.1) attaches the bisphosphonate via a **non-cleavable alkyl-amide linker** (`-CH2-CH2-C(=O)NH-CH2-CH2-C(OH)(PO3H2)2`, `MW 632.5`, `cLogP < 0`, `TPSA > 210 Å²`, tetra-anionic at pH 7.4). Once immobilized on hydroxyapatite, an intact polyanionic bisphosphonate conjugate cannot cross plasma/nuclear membranes to inhibit nuclear Mediator kinase `CDK8` or cytosolic `PIM2`, nor diffuse into negatively charged sulfated-GAG avascular hyaline cartilage. Achieving synovial/cartilage/intracellular activity requires an engineered **acid- or cathepsin-K-cleavable linker**, which unavoidably increases local-to-systemic free-warhead spillover into GI crypts.
3. **Omitted Contradictory Cartilage/Bone Biology & `CDK19` Blindspot:**
   - *Kang et al.* (`PMID: 32101625`, cited in Paper 2 as "additive") explicitly reported that **inhibition of `NPY2R` *but not `NPY1R`* ameliorated NPY-mediated cartilage degradation**, directly contradicting *Liu et al.* (`PMID: 41542094`).
   - *Ando et al.* (`PMID: 39805602`, Paper 1 Ref 7) showed oral CDK8 inhibitor `23d` increased **cortical, *not* trabecular** bone in OVX rats (subchondral RA bone is trabecular).
   - *Wells et al.* (`PMID: 42637709`, Paper 1 Ref 8) demonstrated arrest of spontaneous OA chondrocyte hypertrophy in STR/Ort mice—**not** regeneration of eroded adult human RA hyaline cartilage.
   - `OpenRubyPaper1` never docked or analyzed **`CDK19`** (>97% ATP-site identity to `CDK8`), which co-mediates the multi-organ/GI crypt toxicity documented in *Clarke et al.* (`PMID: 27935476`) and macrophage Fc-phagocytosis impairment in *Kolodziejczyk et al.* (`PMID: 41123539`).

---

## 3. Audit of Molecular Selectivity Claims (Flexible AutoDock Vina Re-Audit)

Inspection of [dock_with_real_vina.py](file:///e:/workFolder6/research6_first_principles_ra/dock_with_real_vina.py) and generated `.pdbqt` files in `vina_docking/` revealed four severe protocol defects:
1. **Frozen Single-Conformer Ligands (`TORSDOF 0`, `BRANCH = 0`):** Every ligand was written as one rigid block (`ENDROOT / TORSDOF 0`), disabling all 4–5 rotatable bonds. This both disabled Vina's conformational entropy divisor ($1 + 0.05846 \cdot N_{\text{rot}} = 1.23\text{–}1.29$, inflating $|\Delta G|$ by `23–29%`) and created spurious steric clashes when one frozen conformer was placed into a paralog pocket (`3VBV`).
2. **Zero Receptor Polar Hydrogens (`HD = 0`) & Mistyped Nitrogens (`NA = 383–877`, `N = 0`):** Stripping all hydrogens without adding polar `HD` atoms eliminated **every receptor H-bond donor** (including the critical kinase hinge backbone NH in `CDK8`, `PIM2`, `PIM1`, `CDK9`), while typing all protein nitrogens as H-bond acceptors (`NA`).
3. **Wrong Physiological pH 7.4 Protonation States:** Basic amines (`NVX-CDK8-01`, `NVX-PIM2-02`) and the carboxylic acid of `NVX-Y1R-03` (claimed `pKa ~3.5`) were all docked neutral.
4. **Omitted Paralogs & Conjugates:** `PIM3`, `CDK19`, and the actual bisphosphonate conjugates (`NVX-CDK8-BP01`, `NVX-CP-BP01`) were never docked.

### Quantitative Selectivity Collapse Under Proper Flexible Docking
Re-docking with `Meeko` rotatable torsion trees (`TORSDOF 4–5`), receptor polar hydrogens (`HD = 201–282`), corrected AD4 nitrogen types, and `exhaustiveness = 16` ([flexible_vina_reaudit.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/flexible_vina_reaudit.csv)):

| Ligand & Protocol | `CDK8` (`5XS2`) | `PIM2` (`4X7Q`) | `PIM1` (`3VBV`) | `CDK9` (`3BLQ`) | `PIM2/PIM1` Fold | `CDK8/PIM1` Fold | `CDK8/CDK9` Fold |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`NVX-PIM2-02` — Original Broken (`TORSDOF=0, HD=0`)** | `-9.45` | `-9.08` | `-7.68` | `-8.68` | **`10.6x`** *(artifact)* | **`19.9x`** *(artifact)* | **`3.7x`** *(artifact)* |
| **`NVX-PIM2-02` — Audited Flexible (pH 7.4, Polar H)** | `-9.06` | `-8.91` | `-8.82` | `-8.88` | **`1.2x`** *(COLLAPSED)* | **`1.5x`** *(COLLAPSED)* | **`1.3x`** *(COLLAPSED)* |
| **`NVX-PIM2-02` — Audited Flexible (Neutral, Polar H)** | `-9.17` | `-9.00` | `-9.15` | `-8.77` | **`0.8x`** *(worse than PIM1!)* | **`1.0x`** *(NONE)* | **`1.9x`** *(NONE)* |
| **`NVX-CDK8-01` — Original Broken (`TORSDOF=0, HD=0`)** | `-10.24` | `-9.73` | `-9.81` | `-9.69` | `0.9x` | `2.1x` | `2.5x` |
| **`NVX-CDK8-01` — Audited Flexible (pH 7.4, Polar H)** | `-9.83` | `-9.63` | `-9.38` | `-8.31` | `1.5x` | `2.1x` | `12.9x` |
| **`NVX-Y1R-03` — Original Broken (Neutral `-COOH`, `TORSDOF=0`)** | — | — | — | — | `NPY1R(5ZBQ)=-10.20` vs `NPY2R(7DDZ)=-10.81` (`0.4x`) | | |
| **`NVX-Y1R-03` — Audited Flexible (Anionic `-COO-` pH 7.4)** | — | — | — | — | **`NPY1R(5ZBQ)=-11.89` vs `NPY2R(7DDZ)=-10.46` (`11.2x`)** | | |

**Verdict:** The central selectivity claim of both `OpenRubyPaper1` (pivoting to `NVX-PIM2-02`/`NVX-CP-BP01` for `10.6–20x` `PIM1` sparing) and `OpenRubyPaper2` (`10.6x` `PIM2/PIM1` selectivity) was **100% an artifact of frozen-conformer, hydrogen-stripped docking**. Even with flexible docking, AutoDock Vina's standard error ($\pm 1.5\text{–}2.0\text{ kcal/mol}$) prohibits claiming kinase isoform selectivity without wet-lab biochemical $K_i$/ADP-Glo panels.

---

## 4. Audit of QSP Mathematics & Original Clinical Validation Pipeline

### 4.1 Mathematical & PK Defects in `run_fp_qsp_simulation.py`
1. **Artificial `D_local <= 2.5` Ceiling Shielded Paper 1 from Worst-Case Stress:** For `NVX-CDK8-BP01` (`k_in = 1.8, k_clear_loc = 0.25`), unclipped steady-state `D_local` was `7.20` (Base) and `4.00` (Worst, `k_clear_loc * 1.8 = 0.45`). Both hit `np.clip(..., 0.0, 2.5)`, giving **identical steady-state `Hill_occ = 0.820` in Base and Worst-Case**! Conversely, `NVX-PIM2-02` (`1.50` Base → `0.83` Worst) was unclipped and suffered an extra `-18%` occupancy penalty (`0.732 → 0.602`), mathematically biasing Paper 1 over Paper 2.
2. **Broken `local_to_sys_safety_ratio` Formula:** Line 175 computed `1.0 / sys_leak`, ignoring `k_clear_loc`, `k_clear_sys`, clipping, and `worst_case` (reporting `8.3x` in both Base and Worst-Case even though worst-case increased `sys_leak` by `1.6x` and `k_clear_loc` by `1.8x`).
3. **Non-Stationary Baseline Drift:** Untreated SoC controls decayed from $I = 1.000$ (M0) → `0.864` (M12) → `0.779` (M24) → `0.734` (M36), producing a spurious `-9.9%` 12-month inflammation reduction and `-9.3%` M30 CTX reduction with zero drug.
4. **Unpaired Random Seeds (`42` vs. `142`):** Running `worst_case=True` with `seed = SEED + 100` confounded Monte Carlo noise with treatment degradation (e.g., `NVX-PTH2R-04` M24 erosion shifted `+7.83% → +8.03%` despite zero bone coupling).

### 4.2 Data Leakage, Leverage Artifacts, and Outcome Mismatches in `clinical_validation/`
1. **Calibration Contamination & Single-Point Leverage Collapse:** `Trial4_DESIRABLE_Denosumab` reused `denos_oc = 0.86` (already calibrated in `PROVENANCE`). Removing this calibrated zero-inflammation anchor collapses the reported validation metrics on the 4 out-of-sample anti-inflammatory drug classes:

| Endpoint (Original Locked Model) | Original All 5 Trials (incl. Calibrated `DESIRABLE`) | Excluding `DESIRABLE` (4 Out-of-Sample Classes) | Audit Diagnosis |
| :--- | :---: | :---: | :--- |
| **Inflammation Reduction (%)** | `MAE = 6.6`, **`r = +0.909`** | `MAE = 7.1`, **`r = -0.429`** (`rho = -0.400`) | Headline `r = 0.909` was **100% a single-point leverage artifact**. |
| **Bone Erosion Inhibition (%)** | `MAE = 13.4`, `r = +0.553` | `MAE = 9.8`, `r = +0.753` | `DESIRABLE Q6M` trough blindness (`+27.9%` err) hurt all-5 MAE. |
| **Cartilage / JSN Inhibition (%)** | `MAE = 30.5`, **`r = +0.971`** | **`MAE = 36.7`**, **`r = +0.531`** | Severe linear catabolism bias; `r = 0.971` inflated by `DESIRABLE`. |
| **Clinical Remission Rate (%)** | `MAE = 22.0`, `r = +0.071` | **`MAE = 27.5`**, **`r = -0.569`** | Discontinuous 57-pt threshold cliff + Boolean/DAS28 mismatch. |

2. **Mixed Endpoint Definitions, Timepoints & Trial Populations:**
   - `RA-BEAM` (`compute_validation_metrics_and_plot.py` lines 60–64) paired **W12** DAS28-CRP (`39.1%`), **W24** radiographic (`67.9%`/`63.0%`), and **W52 ACR/EULAR Boolean remission (`15.6%`)** against 12-month QSP predictions and **DAS28 < 2.6** remission in `LITHE` (`48.0%`), `AIM` (`23.8%`), and `IMAGE` (`30.5%`).
   - `DESIRABLE` entered **incremental** remission (`0.0%`) and an unverified `5.0%` inflammation placeholder, while the other 4 trials entered **total unadjusted** active-arm remission and DAS28 reduction.
   - The TNF-i-refractory control arm (`DAS28 3.2–4.5`) was silently reused as an MTX-only placebo arm across MTX-IR (`LITHE`, `RA-BEAM`, `AIM`) and **MTX-naive** (`IMAGE`, placebo DAS28 drop `33.3%`, remission `12.6%`) populations.

---

## 5. Mechanistic Model Corrections (`revised_ra_joint_qsp.py`)

Implemented in [revised_ra_joint_qsp.py](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/revised_ra_joint_qsp.py) (`N = 2,000`, `seed = 42`, daily resolution `DT = 1 day`, verified on the 5-trial development set in [development_set_revised_check.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/development_set_revised_check.csv) **before** cryptographic lock):

1. **Cartilage / JSN Deficiency Fix:** Replaced linear `0.42 * I` with cooperative cytokine-threshold Hill catabolism ($n_C = 3.0, K_{I,C} = 0.78$), grounded in cooperative IL-1β/TNF-α induction of `MMP-13`/`ADAMTS-5` and clinical LDA/remission JSN thresholds (*Aletaha & Smolen*). Development-set JSN MAE dropped from `30.5%` (`36.7%` ex-Denosumab) to **`7.1%`** (`8.6%` ex-Denosumab, `r = +0.976`).
2. **Remission Cliff Fix:** Replaced deterministic `I_M24/I_M12 <= 0.55` with patient-level continuous `DAS28` trajectories ($\mu_{\text{BL}}$ per trial cohort, $\sigma_{\text{BL}} = 0.90$, responder dispersion $\sigma_{\text{resp}} = 0.32$, PRO/clinical residual $\sigma_\varepsilon = 0.65$, verified IL-6R direct hepatic CRP/ESR suppression `-0.45` for anti-IL-6R mAbs) and explicit separation of **DAS28 < 2.6** vs. **ACR/EULAR Boolean** remission. Development-set DAS28 remission MAE dropped from `22.0%` (`27.5%` ex-Denosumab) to **`5.6%`** (`r = +0.970`), and `RA-BEAM` Boolean remission matched `15.6%` vs. `15.6%`.
3. **Multi-Dose Clinical PK & Unclipped De Novo PK Fix:** Replaced square-wave dosing with discrete dosing schedules (`QD`, `BID`, `Q2W`, `Q4W`, `Q3M`, `Q6M`, `Q24W`) using verified **FDA prescribing-information terminal half-lives** (e.g., Denosumab $t_{1/2} = 25.4\text{ d}$ automatically separates `DESIRABLE Q6M` `49.9%` vs. `48.0%` obs from `DESIRABLE Q3M` `69.8%` vs. `77.6%` obs with zero ad hoc Q6M tuning). Removed the `D_local <= 2.5` ceiling, computed true `AUC(D_local)/AUC(D_sys)` ratios, enforced stationary untreated equilibrium (`M36 synovitis = 100.0%`, `M30 CTX = 0.0%`), paired identical seeds (`42`) across Base and Worst-Case, and enforced physiological homeostatic bone remodeling (preventing false net bone fill under standard biologics/Denosumab).

---

## 6. True Blinded Evaluation on 5 Completely Untouched Phase 3 Trials (Zero Retroactive Tuning)

### Cryptographic Pre-Unblinding Lock ([UNTOUCHED_PRE_UNBLINDING_LOCK.json](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/UNTOUCHED_PRE_UNBLINDING_LOCK.json))
- **Revised Simulator (`revised_ra_joint_qsp.py`):** `SHA-256 = dd5786bd089b65ab9bcbd0b400ebe546b9b037285ad1fa5786574f806d3e6bbe`
- **Locked Predictions (`untouched_predictions_LOCKED.csv`):** `SHA-256 = 7a3bf5223cc630e12e5b8521f5fe4847cee2b275344b98378917b2f3810e08e5`
- **Strict Protocol:** Zero Denosumab / zero calibration-set drugs. All drugs within a mechanism class (Anti-TNF, Anti-IL-6R, Oral-JAKi) shared **identical class-level PD parameters**, differing *only* by FDA-label $t_{1/2}$, dosing interval $\tau$, and dose ratio (`150/200` for Sarilumab). Zero parameters were edited after fetching live ClinicalTrials.gov v2 and PubMed outcomes.

### 6.1 Trial-by-Trial Untouched Outcomes ([untouched_validation_trial_by_trial.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/untouched_validation_trial_by_trial.csv))

| Untouched Trial & Arm (FDA Label $t_{1/2}, \tau$) | Struct. TP | Pred / Obs mTSS Inhib (`Err`) | Remiss. TP & Scale | Pred / Obs Remiss (`Err`) | Honest Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`RAPID 1`** (`NCT00152386`, Certolizumab 200mg Q2W; $14\text{d}, 14\text{d}$) | W52 | `67.9%` / `85.7%` (`-17.8`) | W24 `DAS28-ESR<2.6` | `24.9%` / `9.4%` (**`+15.5`**) | W52 DAS28 drop accurate (`51.5%` vs `49.3%`); **FAILED `DAS28-ESR` remission**. |
| **`SELECT-COMPARE`** (`NCT02629159`, Upadacitinib 15mg QD; $11\text{h}, 1\text{d}$) | W26 | `53.6%` / `73.9%` (**`-20.3`**) | W26 `DAS28-CRP<2.6` | `34.8%` / `41.0%` (`-6.2`) | Strong `DAS28-CRP` remission (W48 `42.1%` vs `41.0%`); **FAILED W26 mTSS onset lag**. |
| **`SELECT-COMPARE`** (`NCT02629159`, Adalimumab 40mg Q2W; $14\text{d}, 14\text{d}$) | W26 | `51.5%` / `89.1%` (**`-37.6`**) | W26 `DAS28-CRP<2.6` | `34.2%` / `27.5%` (`+6.7`) | **FAILED W26 mTSS lag** & missed UPA > ADA superiority at W48 (`42.5%` vs `28%`). |
| **`MOBILITY`** (`NCT01061736`, Sarilumab 200mg Q2W; $21\text{d}, 14\text{d}$) | W52 | `71.8%` / `91.0%` (`-19.2`) | W24 `DAS28-CRP<2.6` | `51.7%` / `34.1%` (**`+17.6`**) | Captured 200 > 150 dose gradient; **FAILED W24 remission (IL-6R shift overshoot)**. |
| **`MOBILITY`** (`NCT01061736`, Sarilumab 150mg Q2W; $10\text{d}, 14\text{d}$) | W52 | `60.8%` / `67.6%` (`-6.8`) | W24 `DAS28-CRP<2.6` | `31.3%` / `27.8%` (`+3.5`) | **STRONG** on both W52 mTSS (`-6.8`) and W24 remission (`+3.5`) via TMDD PK. |
| **`ORAL Scan`** (`NCT00847613`, Tofacitinib 5mg BID; $3\text{h}, 0.5\text{d}$) | M6 | `52.6%` / `74.5%` (**`-21.9`**) | M12 `DAS28-CRP<2.6` *(ESR: `9.8%`)* | `32.8%` / `28.8%` (`+4.0`) *(ESR err **`+23.0`**)* | **STRONG** on `DAS28-CRP` (`+4.0`); **FAILED M6 mTSS lag** & **FAILED `DAS28-ESR` (`+23.0`)**. |
| **`GO-FORWARD`** (`NCT00264550`, Golimumab 50mg Q4W; $14\text{d}, 28\text{d}$) | W24 | `47.7%` / `0/0 (N/A)` | W24 `DAS28-CRP<2.6` | `22.2%` / `21.5%` (`+0.7`) | **STRONG** on remission (`+0.7`); **FAILED structural** (zero placebo progression `0.00`). |

### 6.2 Aggregate Untouched Error Summary & Explicit Failure Modes ([untouched_validation_error_summary.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/untouched_validation_error_summary.csv))

| Untouched Validation Subset (Zero Retroactive Tuning) | $n$ | MAE (% pts) | RMSE (% pts) | Signed Bias | Pearson $r$ | Spearman $\rho$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Clinical Remission — `DAS28-CRP < 2.6` Arms** | 6 | **`6.5`** | **`8.4`** | `+4.4` | `0.588` | **`0.771`** |
| **Clinical Remission — All 7 Arms (Mixed CRP + ESR)** | 7 | **`7.7`** | **`9.7`** | `+6.0` | `0.636` | **`0.821`** |
| **Structural mTSS Inhibition — W52 Matched Arms** | 3 | `14.6` | `15.6` | `-14.6` | **`0.990`** | **`1.000`** |
| **Structural mTSS Inhibition — W24/W26 Matched Arms (FAILURE)** | 3 | **`26.6`** | **`27.7`** | **`-26.6`** | `-0.895` | `-1.000` |
| **Structural mTSS Inhibition — All 6 Progressive Arms Combined** | 6 | `20.6` | `22.5` | `-20.6` | `0.408` | `0.200` |

**Five Documented Untouched Failure Modes (Remaining Model Deficiencies):**
1. **`DAS28-ESR < 2.6` vs. `DAS28-CRP < 2.6` Uncalibrated Offset:** `DAS28-ESR` is ~0.6–0.8 units stricter than `DAS28-CRP`, causing `+15.5%` (`RAPID 1`) and `+23.0%` (`ORAL Scan` ESR `9.8%` vs. CRP `28.8%`) over-predictions.
2. **Early W24/W26 Radiographic Onset Lag (`-20%` to `-38%`):** Real biologics and JAKi suppress radiographic progression by `74–89%` within 6 months, whereas our `I → OC → E` relaxation lags at `~52–54%` at W24 before rising to `~68–72%` by W52.
3. **High-Occupancy IL-6R Remission Overshoot:** Applying a fixed `-0.45` hepatic CRP shift at high steady-state occupancy (`0.840`) over-predicted `MOBILITY` Sarilumab 200 mg W24 remission (`51.7%` vs. `34.1%`).
4. **Intra-Class Head-to-Head Blindness:** Using identical class-level PD missed Upadacitinib's real clinical superiority over Adalimumab in `SELECT-COMPARE` (`41%` vs. `28%`).
5. **Zero-Progression Baseline Cohorts (`GO-FORWARD`):** Relative `% mTSS inhibition` breaks down (`0/0`) when background MTX controls exhibit zero radiographic progression.

---

## 7. Preserved Original vs. Audited Revised Re-Evaluation of OpenRubyPaper 1 & 2 Candidates

Full revised dataset: [revised_openruby_papers_qsp_results.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/revised_openruby_papers_qsp_results.csv); comparative 4-panel figure: [fig_independent_audit_and_untouched_validation.png](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/fig_independent_audit_and_untouched_validation.png).

| Regimen & Source Paper | Original Preserved M24/M36 Erosion (%) | **Revised Audited M24/M36 Erosion (%)** | Original M24 Cartilage (pts) | **Revised M24 Cartilage (pts)** | Original M36 Synovitis (%) | **Revised M36 Synovitis (%)** | Original / **Revised True AUC Loc:Sys** | Original → **Revised 4-Gate Verdict** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **SoC TNF-i Control** (Base) | `+7.83 / +14.48` | **`+7.77 / +15.58`** | `-4.11` | **`-4.91`** | `85.0` *(drift)* | **`100.0`** *(stationary)* | `1.0x` / **`1.0x`** | `0/4` → **`0/4`** |
| **Denosumab Q6M** (Base, Stop M24) | `+2.43 / +13.94` | **`+3.89 / +11.79`** | `-4.11` | **`-4.91`** | `85.0` | **`100.0`** | `1.0x` / **`1.0x`** | `0/4` → **`0/4`** |
| **Paper 1: `NVX-CDK8-BP01`** (As-Drawn Non-Cleavable, Base) | `-7.33 / -17.63` | **`+3.08 / +8.20`** | `+1.93` | **`-4.25`** | `46.5` | **`97.5`** | `8.3x` / **`27.3x`** | `4/4` → **`0/4`** *(FAILS)* |
| **Paper 1: `NVX-CDK8-BP01`** (As-Drawn Non-Cleavable, Worst) | `+1.78 / +2.06` | **`+6.12 / +13.32`** | `-1.71` | **`-4.69`** | `68.9` | **`99.3`** | `8.3x` / **`10.2x`** | `0/4` → **`0/4`** |
| **Paper 1: Redesigned Cleavable `NVX-CP-BP01`** (Base) | `-8.05 / -19.24` | **`+0.78 / +1.39`** | `+2.33` | **`-1.53`** | `42.2` | **`59.6`** | `8.3x` / **`11.7x`** | `4/4` → **`1/4`** *(Autoimmune only)* |
| **Paper 1: Redesigned Cleavable `NVX-CP-BP01`** (Worst) | `+1.35 / +0.84` | **`+4.89 / +9.91`** | `-1.53` | **`-3.73`** | `65.2` | **`83.7`** | `8.3x` / **`4.4x`** *(GI fail)* | `0/4` → **`0/4`** |
| **Paper 1: Cleavable `NVX-CP-BP01 + NVX-Y1R-03`** (Base) | `-13.14 / -28.95` | **`-1.47 / -2.24`** | `+2.84` | **`-1.14`** | `42.2` | **`59.6`** | `6.7x` / **`10.9x`** | `4/4` → **`3/4`** *(Fails Cartilage)* |
| **Paper 1: Cleavable `NVX-CP-BP01 + NVX-Y1R-03`** (Worst) | `-0.63 / -2.44` | **`+4.51 / +9.41`** | `-1.32` | **`-3.57`** | `65.2` | **`83.7`** | `6.7x` / **`4.1x`** *(GI fail)* | `2/4` → **`0/4`** *(FAILS ALL)* |
| **Paper 2: Dual `NVX-PIM2-02 + NVX-Y1R-03`** (Base) | `-3.28 / -5.80` | **`-0.24 / -0.13`** | `-1.85` | **`-0.67`** | `61.5` | **`53.3`** | `2.9x` / **`6.3x`** | `3/4` → **`2/4`** *(Marginal fill)* |
| **Paper 2: Dual `NVX-PIM2-02 + NVX-Y1R-03`** (Worst) | `+3.98 / +7.48` | **`+5.03 / +9.64`** | `-3.27` | **`-3.35`** | `75.8` | **`78.3`** | `2.9x` / **`2.3x`** | `0/4` → **`0/4`** |

---

## 8. Remaining Uncertainties & Mandatory Experimental Actions Before Any Advancement

1. **Zero Wet-Lab Evidence Exists for Any `NVX-*` Compound:** All potency, selectivity, bone-anchor release, and efficacy parameters remain unvalidated *in silico* hypotheses.
2. **Immediate Medicinal Chemistry Redesign Required:**
   - `NVX-PIM2-02` must be redesigned or replaced before synthesis, as flexible docking shows **zero `PIM2/PIM1` or `CDK8/PIM1` selectivity (`0.8x–1.5x`)**.
   - `NVX-CDK8-BP01` / `NVX-CP-BP01` requires replacing the non-cleavable alkyl-amide linker with a verified **cathepsin-K or acid-labile cleavable bone-release linker**, plus head-to-head GI crypt toxicity vs. joint `pSTAT1-Ser727` margin testing (`>=10x`) against both `CDK8` and `CDK19`.
3. **Cartilage Regeneration Remains Unproven:** Neither Paper 1 nor Paper 2 achieves net positive cartilage regeneration (`>0 pts`) in the revised model—even in Base-Case—because adult human RA hyaline cartilage repair lacks verified quantitative *in vivo* anabolic kinetics; the clinically realistic near-term target is **cartilage preservation (`77–86%` reduction in loss)** rather than regrowth.

---

## 9. Complete Audit Archive (Preserved Originals + Revised Artifacts)
- **Preserved Originals (Verified Unmodified):** [OpenRubyPaper1.md](file:///e:/workFolder6/research6_first_principles_ra/OpenRubyPaper1.md), [OpenRubyPaper2.md](file:///e:/workFolder6/research6_first_principles_ra/OpenRubyPaper2.md), [run_fp_qsp_simulation.py](file:///e:/workFolder6/research6_first_principles_ra/simulation/run_fp_qsp_simulation.py), [CLINICAL_VALIDATION_REPORT.md](file:///e:/workFolder6/research6_first_principles_ra/clinical_validation/CLINICAL_VALIDATION_REPORT.md), [dock_with_real_vina.py](file:///e:/workFolder6/research6_first_principles_ra/dock_with_real_vina.py)
- **Audited & Revised Pipeline:** [revised_ra_joint_qsp.py](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/revised_ra_joint_qsp.py), [UNTOUCHED_PRE_UNBLINDING_LOCK.json](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/UNTOUCHED_PRE_UNBLINDING_LOCK.json), [untouched_predictions_LOCKED.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/untouched_predictions_LOCKED.csv), [untouched_validation_trial_by_trial.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/untouched_validation_trial_by_trial.csv), [untouched_validation_error_summary.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/untouched_validation_error_summary.csv), [revised_openruby_papers_qsp_results.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/revised_openruby_papers_qsp_results.csv), [flexible_vina_reaudit.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/flexible_vina_reaudit.csv), [verified_pmids_audit.json](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/verified_pmids_audit.json), [fig_independent_audit_and_untouched_validation.png](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/fig_independent_audit_and_untouched_validation.png)
