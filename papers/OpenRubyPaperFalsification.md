# Forensic Falsification Audit of OpenRuby (`v1`–`v4`): Rejected Therapeutic Candidates, Simulator Failure Modes, Structural Docking Artifacts, and Clinical Data Leakage

**Project:** OpenRuby — First-Principles Rheumatoid Arthritis Quantitative Systems Pharmacology & Governance Initiative  
**Document Type:** Companion Falsification & Negative-Results Manuscript (`OpenRubyPaperFalsification`)  
**Companion Official Paper:** *OpenRubyPaperOfficial: First-Principles Mechanistic Quantitative Systems Pharmacology of Rheumatoid Arthritis Joint Destruction: Single-Shot Blinded External Validation of the OpenRuby `v5` Simulator*  
**Date:** December 28, 2026  
**Preservation Guarantee:** All original failed artifacts (`v1`–`v4` scripts, predictions, lockfiles, and gate statuses) remain 100% preserved unmodified for transparent historical comparison.

---

## Abstract

**Background:** Computational drug discovery and quantitative systems pharmacology (QSP) pipelines rarely publish complete, quantitative records of rejected candidates, falsified simulators, broken docking protocols, and clinical validation data leakage. Yet rigorous documentation of failure modes is essential to prevent silent error reintroduction and to establish why an updated pipeline (`v5`, presented in *OpenRubyPaperOfficial*) warrants scientific trust.

**Methods:** Three independent forensic audits were conducted across all historical OpenRuby iterations (`OpenRubyPaper 1`, `OpenRubyPaper 2`, `v3_benchmarked_discovery / FINAL_2`, and `v4_validated_pipeline / OpenRuby3.md`). Audits combined: (i) live NCBI PubMed E-utilities citation verification across >85 cited PMIDs, (ii) live RCSB PDB entity verification and flexible pH 7.4 polar-hydrogen AutoDock Vina re-docking, (iii) single-bug mechanistic ablation testing on `v1`/`v2` and `v3` (`FINAL_2`), (iv) workspace-wide chronological timestamp and clinical trial identifier (NCT) reconciliation against ClinicalTrials.gov v2 XML, PubMed Central full-text XML, and openFDA Prescribing Information, and (v) automated regression-test verification.

**Results:** Every previously proposed OpenRuby therapeutic candidate (`NVX-CDK8-01`, `NVX-PIM2-02`, `NVX-CDK8-BP01`, `NVX-CP-BP01`, `ZOL-NVX-CP-BP02`, `NVX-Y1R-03`, `NVX-GPR120-01`, `NVX-LXRB-01`, `Anti-ROR2 VHH`, and `FINAL_2`) failed independent verification. Specifically: (1) `NVX-PIM2-02`'s claimed `10.6x–19.9x` `PIM1`-sparing kinase selectivity was a `100%` protocol artifact of frozen-conformer (`TORSDOF = 0`) and hydrogen-stripped (`HD = 0`) AutoDock Vina inputs, collapsing to `1.2x–1.5x` (`0.8x` neutral) under flexible polar-H pH 7.4 docking; (2) `FINAL_2`'s claimed `4/4` worst-case pass collapsed under every single independent bug fix (`0/4 FAIL`, M24 cartilage `-2.75 pts`, M36 `-5.38 pts`), rested on two non-existent molecular structures, misidentified PDB `6OSN` (a 98-residue ROR2 Kringle monomer from a rabbit antitumor Fab, not a VHH nanobody), and ignored contradictory `ROR2` bone-homeostasis and Robinow-syndrome safety biology; (3) `v4`'s single-shot holdout validation suffered a 41–54 minute cross-directory leakage event that misclassified previously unblinded `MOBILITY` (`NCT01061736`) and `ORAL Scan` (`NCT00847613`) as "unseen," proposed three more already-unblinded trials (`RAPID 1`, `SELECT-COMPARE`, `GO-FORWARD`) for `v5`, and conflated `C-EARLY` (`NCT01519791`, baseline `DAS28-ESR = 6.70`) with `C-OPERA` (`NCT01451203`, baseline `5.4–5.5`), fabricating a `64.6%` inflammation drop (true `54.0%`); (4) removing leaked trials exposed that `v4` failed **both** structural gates (`2/4 FAIL`: Erosion `MAE = 22.3% > 18%`, JSN `MAE = 22.2% > 18%`; and `3/4 FAIL` against `C-EARLY` primary sustained remission `28.9%`), compounded by a `30x` Denosumab $K_d$ contradiction between `v4` calibration (`0.05 nM`) and `test_P5` (`1.5 nM`) and `0.0%` placebo remission across all five trials.

**Conclusions:** Zero early OpenRuby candidates survived hostile falsification. However, every single documented defect mapped directly onto an architectural correction, automated regression test (`M0`–`M7`, `P1`–`P6`, `L1`–`L9`), or dynamic workspace-wide quarantine rule (`177` permanently barred NCT IDs + `6` non-NCT cohorts) that enabled the rebuilt `v5` simulator to pass all four unmodified external validation gates single-shot (*OpenRubyPaperOfficial*).

**Keywords:** Negative results, scientific falsification, AutoDock Vina artifacts, quantitative systems pharmacology, data leakage forensics, clinical trial quarantine, reproducibility.

---

## 1. Introduction: Why Documenting Falsification Separately Matters

In computational pharmacology, failing hypotheses are commonly discarded without trace, leaving subsequent iterations vulnerable to subtle bug reintroduction and post-hoc bias. During the OpenRuby rheumatoid arthritis (RA) research program, four consecutive simulator generations (`v1`/`v2`, `v3 / FINAL_2`, and `v4`) and ten candidate molecules or regimens were subjected to hostile independent audits before the rebuilt `v5` simulator achieved clean, leakage-free single-shot validation (*OpenRubyPaperOfficial*). This companion falsification manuscript preserves the exact quantitative record of every rejected therapeutic candidate, failed simulation, mathematical error, docking artifact, citation defect, and clinical data-leakage event—and traces precisely how each failure shaped the verified `v5` pipeline.

![Figure F1: Evolution of Clinical Validation Errors Across OpenRuby v1/v2, v4 (Leaked vs. Unseen), and v5](figures/figF1_evolution_of_failures_v1_to_v5.png)
*Figure F1. Out-of-sample mean absolute error (MAE) progression across OpenRuby simulator generations compared against the exact unmodified pre-registered acceptance gates (`16%` inflammation/remission, `18%` erosion/JSN). Leaked `MOBILITY` (`-5.2%` error) artificially rescued `v4`'s JSN MAE from `22.2%` (FAIL) to `17.8%` (PASS by `0.2%`). Only the rebuilt `v5` simulator passed all four unmodified gates cleanly on five genuinely untouched trials.*

---

## 2. Audit 1 — Falsification of `OpenRubyPaper 1 & 2` (`v1`/`v2` Pipeline)

### 2.1 Structural Docking Selectivity Collapse (`TORSDOF = 0`, `HD = 0`, `N = 0`)
Forensic inspection of `dock_with_real_vina.py` and generated `.pdbqt` files uncovered four fatal medicinal chemistry errors that invalidated the central selectivity claims of `OpenRubyPaper 1` and `OpenRubyPaper 2`:
1. **Rigid Single-Conformer Ligands (`TORSDOF 0`, `BRANCH = 0`):** Every ligand was exported as one rigid block (`ROOT..ENDROOT`), disabling all 4–5 rotatable torsions and eliminating AutoDock Vina's conformational entropy divisor $1 + 0.05846 \cdot N_{\text{rot}} \in [1.23, 1.29]$ [Trott & Olson, 2010, `PMID: 19499576`]. Empirically (`test_D7`), stripping `BRANCH` records artificially inflated $|\Delta G|$ by `> 1.5 kcal/mol` (`23–29%`) and induced false steric clashes in paralog pockets (`PIM1` PDB `3VBV`).
2. **Stripped Receptor Polar Hydrogens (`HD = 0`) & Mistyped Nitrogens (`N = 0, NA = 383–877`):** Every kinase hinge backbone H-bond donor was erased, and every protein nitrogen was misclassified as an H-bond acceptor (`NA`).
3. **Wrong Physiological Protonation:** Basic amines (`NVX-CDK8-01`, `NVX-PIM2-02`) and the carboxylic acid of `NVX-Y1R-03` were docked neutral instead of pH 7.4 states.
4. **Omitted Paralogs & Actual Conjugates:** `CDK19` (`>97%` ATP-site identity to `CDK8`, mediating GI crypt toxicity [Clarke et al., 2016, `PMID: 27935476`]), `PIM3`, and the actual bisphosphonate conjugates (`NVX-CDK8-BP01`, `NVX-CP-BP01`) were never docked.

Re-docking with `Meeko` flexible torsion trees (`TORSDOF 4–5`), physiological pH 7.4 protonation, receptor polar hydrogens (`HD = 201–282`), and corrected AD4 atom types (`audit_and_revision/flexible_vina_reaudit.csv`) collapsed `NVX-PIM2-02`'s claimed selectivity completely (Figure F2A):
- **`PIM2 / PIM1`:** `10.6x` (broken) → **`1.2x`** (pH 7.4 flexible; **`0.8x` neutral** — tighter on cardiotoxic `PIM1` than `PIM2`!)
- **`CDK8 / PIM1`:** `19.9x` (broken) → **`1.5x`** (pH 7.4 flexible; `1.0x` neutral)
- **`CDK8 / CDK9`:** `3.7x` (broken) → **`1.3x`** (pH 7.4 flexible)

### 2.2 Complete Ledger of Rejected Therapeutic Candidates (Waves 1–6)

| Rejected Candidate / Regimen | Original Claimed Mechanism & Paper | Fatal Falsification Grounds | Final Disposition |
| :--- | :--- | :--- | :--- |
| **`NVX-PIM2-02`** | Dual `CDK8`/`PIM2` inhibitor with `10.6x–19.9x` `PIM1` sparing (Paper 1 & 2) | Selectivity collapsed to **`1.2x–1.5x` (`0.8x` neutral)** under flexible polar-H Vina; `PMID: 26064888` sign-inverted (`PIM2` was anti-inflammatory). | **REJECTED** |
| **`NVX-CDK8-01`** | Selective `CDK8` inhibitor (Paper 1) | `2.1x` `CDK8/PIM1` ratio fails `>=10x` gate; `CDK19` (`>97%` ATP-site identity) toxicity blindspot (`PMID: 27935476`). | **REJECTED** |
| **`NVX-CDK8-BP01`** *(as-drawn amide)* | Bone-mineral bisphosphonate `CDK8` conjugate (`4/4` Base pass, Paper 1) | Non-cleavable tetra-anionic alkyl-amide (`TPSA > 210 Å²`, `cLogP < 0`) yields **`0.0 nM` intracellular occupancy** (`test_P2`); assigned unsupported LLPC kill (`0.65`); drops to **`0/4 PASS`** in revised QSP. | **REJECTED** |
| **`NVX-CP-BP01`** *(redesigned cleavable)* | Cleavable bone-mineral `CDK8`/`PIM2` prodrug (Paper 1) | Rapid synovial efflux (`t1/2 ~ 37 min`) caps local:systemic AUC ratio at **`4.1x–4.4x`** in worst-case (failing Paper 1's own `>=10x` GI crypt safety gate, `test_P3`); **`0/4 PASS`** worst-case. | **REJECTED** |
| **`NVX-Y1R-03`** | Oral `NPY1R` antagonist for cartilage regeneration (Paper 1 & 2) | Contradicted by *Kang et al.* (`PMID: 32101625`: **`NPY2R`, not `NPY1R`**, ameliorates NPY cartilage degradation); fails net cartilage regeneration in revised QSP (`-0.67` to `-3.57 pts`). | **REJECTED** |
| **`NVX-LXRB-01`** (Wave 6) | `LXRβ` agonist | Positive **PAINS ene-rhodanine alert** (`test_D2`); decoy detergent/lipid pocket selection (`6NBF` CLR/PLM, `test_D3`). | **REJECTED** |
| **`NVX-GPR120-01`** (Wave 5) | `GPR120` agonist | Broken `TORSDOF=0` docking; under flexible polar-H Vina shifts `-3.22 kcal/mol` (`-6.66 → -9.88`) and remains unselective vs. `GPR40` (`4PHU`, `-9.97`, **`0.87x`**). | **REJECTED** |
| **`ZOL-NVX-CP-BP02` + `Anti-ROR2 VHH` (`FINAL_2`)** | 3-drug combo claiming `4/4` worst-case pass (`v3_benchmarked_discovery`) | **Two non-existent molecules** (zero SMILES/sequence); PDB `6OSN` misidentified; collapses to **`0/4 FAIL`** under single-bug fixes; impossible shared `5.8-month` PK; missed `ROR2` Robinow-syndrome / osteoblast kill gate. | **REJECTED** |

### 2.3 Live PubMed Citation Audit (6 Material Defects) & `v1`/`v2` Mathematical Bugs
Live verification of all 45 PMIDs in `OpenRubyPaper 1 & 2` (`audit_and_revision/verified_pmids_audit.json`) exposed:
1. **Wrong PMID (`18438843`):** Cited across both papers and the provenance table as *Cohen 2008* for Denosumab/osteomorph rebound; actual `PMID: 18438843` is *Morgan et al., 2008* on HLA-DRB1 genetics! True Cohen 2008 is `PMID: 18438830`, and osteomorph recycling is *McDonald et al., Cell 2021* (`PMID: 33636130`).
2. **Fabricated Author List (`PMID: 30793301`):** Cited as *Yamada T, Park CS, Burns A et al.*; actual authors are *Amirhosseini M, Bernhardsson M, Lång P et al.* (*J Cell Physiol* 2019).
3. **Misread Stability Sentence (`PMID: 24357414`, *Yang et al., Pharm Res 2014*):** Cited for `>=1 month` *in vivo* bone retention (`k_clear_loc = 0.25/mo`) and reduced systemic exposure; the abstract actually reported `>=1 month` *solution shelf stability* and *prolonged plasma circulation* (opposite of GI-sparing!). Similarly, `PMID: 28721611` (*Yang et al., 2017*) required **daily subcutaneous injections**.
4. **Sign-Inverted Citation (`PMID: 26064888`, *Yin et al., 2015*):** Cited to justify `PIM2` inhibition in RA synovium, whereas Yin et al. reported `Pim-2` overexpression was **anti-inflammatory** and maintained synovial homeostasis.
5. **Preprint Presented as Peer-Reviewed:** `PMID: 42528559` (`medRxiv` preprint).
6. **Contradictory Biology Omitted:** *Kang et al.* (`PMID: 32101625`, `NPY2R` not `NPY1R`), plus `v1`/`v2` QSP bugs: hard `D_local <= 2.5` clipping that shielded `NVX-CDK8-BP01` from worst-case clearance stress (`Hill_occ = 0.820` identically in Base and Worst-Case), hardcoded `local_to_sys = 1 / sys_leak`, non-stationary untreated baseline drift (`-15%` synovitis decay with zero drug), unpaired seeds (`42` vs. `142`), and Cohort A clinical validation leverage where removing calibrated `DESIRABLE` collapsed Inflammation $r$ from **`+0.909` to `-0.429`** and raised JSN MAE to **`36.7%`** and Remission MAE to **`27.5%`**.

---

## 3. Audit 2 — Hostile Falsification of `FINAL_2` (`v3_benchmarked_discovery`)

When `v3_benchmarked_discovery` proposed **`FINAL_2` (`ZOL-NVX-CP-BP02 + NVX-Y1R-03 + Anti-ROR2 VHH`)** claiming `4/4` worst-case pass (`M24 cartilage = +0.15 pts`), hostile falsification (`audit_and_revision/FINAL2_FALSIFICATION_AUDIT.md`) proved that `v3` **reintroduced all seven previously audited errors** (including `D_local <= 2.5` shielding, `1 / sys_leak`, untreated drift, unpaired seeds, broken `TORSDOF=0 / HD=0` docking imported verbatim into `dock_w5_vina.py`, and falsely labeling previously unblinded `RA-BEAM` & `IMAGE` as *"strictly held out ... ZERO data leakage"* 29 minutes after unblinding while silently changing `RA-BEAM` observed remission from `15.6%` to `34.0%`).

Worse, `FINAL_2` introduced five fatal new defects:
1. **Single-Bug Collapse (`4/4` → `0/4 FAIL`, Figure F2B):** Fixing **any single bug** destroyed `FINAL_2`'s pass (`final2_falsification_ablations.csv`):

| Single-Bug Ablation on `FINAL_2` (Worst-Case A) | M24 Erosion (%) | M36 Erosion (%) | M24 Cartilage (pts) | M36 Cartilage (pts) | Gates Passed |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`FINAL_2` As-Claimed** (All bugs active, `seed = 142`) | `-0.66` | `-4.52` | `+0.15` | `+0.93` | `4 / 4 PASS` |
| **Fix ONLY #1:** Paired seed (`seed = 42`) | `-0.89` | `-5.03` | `+0.02` | `+0.72` | `4 / 4` *(0.02 razor margin)* |
| **Fix ONLY #2:** Remove `D_local <= 2.5` shielding | **`+1.82`** | `-0.06` | **`-1.02`** | **`-1.14`** | **`1 / 4 FAIL`** |
| **Fix ONLY #3:** Docstring Hill (`n=2.2, K=0.52`) vs. hidden code (`n=4.0, K=0.80`) | `-0.89` | `-5.03` | **`-1.14`** | **`-2.08`** | **`3 / 4 FAIL`** |
| **Fix ONLY #4:** Separate PK for oral `NVX-Y1R-03` & IA `Anti-ROR2 VHH` | `-0.26` | `-2.91` | **`-0.26`** | **`-0.02`** | **`3 / 4 FAIL`** |
| **Fix ONLY #5:** Stationary untreated baseline | **`+0.96`** | `-2.03` | **`-1.12`** | **`-0.89`** | **`1 / 4 FAIL`** |
| **Fix ALL 5 Simultaneously** | **`+3.97`** | **`+4.75`** | **`-2.75`** | **`-5.38`** | **`0 / 4 FAIL`** |

2. **Impossible 3-Modality Single-Compartment PK:** Placed a bone-anchored bisphosphonate (`ZOL-NVX-CP-BP02`), an oral small molecule (`NVX-Y1R-03`), and a 15 kDa intra-articular nanobody (`Anti-ROR2 VHH`, real joint $t_{1/2} \approx \text{hours}$) into **one compartment with `k_clear_loc = 0.12/mo` (`t1/2 ~ 5.8 months`)**, citing *Lawson 2010* (`PMID: 19904734`, FPLC hydroxyapatite column elution times) and *Lawson 2017* (`PMID: 28337806`, rat urinary excretion of `OX14`).
3. **Hidden Docstring vs. Code Cliff:** `v3_calibrated_qsp.py` documented $I^{2.2}/(I^{2.2}+0.52^{2.2})$ while executing $I^{4.0}/(I^{4.0}+0.80^{4.0})$, slashing worst-case cartilage catabolism by 75%.
4. **Non-Existent Molecules & Misidentified PDB `6OSN`:** Zero SMILES for `ZOL-NVX-CP-BP02`, zero sequence for `Anti-ROR2 VHH`, and live RCSB PDB audit proved `6OSN` is an isolated 98-residue human ROR2 Kringle monomer from a rabbit antitumor Fab—**not** a VHH nanobody, **not** from *Thorup et al.* (`PMID: 32938794`), and **not** the WNT5A-binding CRD (*Griffiths et al., eLife 2024*, `PMID: 38780011`), where loss-of-function causes human Robinow syndrome / Brachydactyly type B1.

![Figure F2: Docking Selectivity Collapse and FINAL_2 Single-Bug Falsification Ablations](figures/figF2_docking_selectivity_and_final2_collapse.png)
*Figure F2. Quantitative falsification of OpenRuby Waves 1–5 candidates. (A) Collapse of claimed `10.6x–19.9x` kinase selectivity to `1.2x–1.5x` (`0.87x` for `GPR120/GPR40`) upon fixing frozen-conformer (`TORSDOF=0`) and hydrogen-stripped (`HD=0`) AutoDock Vina protocols. (B) Single-bug ablation waterfall showing `FINAL_2` collapsing from `4/4 PASS` to `0/4 FAIL` (`-2.75 pts` M24, `-5.38 pts` M36 cartilage) when five simulator bugs are corrected.*

---

## 4. Audit 3 — Forensic Audit of `v4_validated_pipeline` & `OpenRuby3.md`

Although `v4` (`v4_mechanistic_pkpd_qsp.py`) eliminated `v3`'s mass-balance and clipping bugs, our independent forensic audit (`audit_and_revision/V4_INDEPENDENT_FORENSIC_AUDIT_AND_QUARANTINE_REPORT.md`) uncovered six critical governance, endpoint, and biophysical failures:

### 4.1 Exact Chronological Forensics of `MOBILITY` & `ORAL Scan` Leakage + Active `v5` Trap Caught
Workspace file timestamps established the exact root cause of data leakage (Figure F3A):
- **`2026-12-28 02:17:24–02:18:10 AM`:** `audit_and_revision/` unblinded and scored five Phase 3 RA trials (`MOBILITY` `NCT01061736` [Genovese et al., 2015, `PMID: 25733246`], `ORAL Scan` `NCT00847613` [van der Heijde et al., 2013, `PMID: 23348607`], `RAPID 1` `NCT00152386` [Keystone et al., 2008, `PMID: 18975346`], `SELECT-COMPARE` `NCT02629159` [Fleischmann et al., 2019, `PMID: 31287230`], and `GO-FORWARD` `NCT00264550` [Keystone et al., 2009, `PMID: 19066176`]).
- **`2026-12-28 02:59:12–03:12:16 AM` (41–54 minutes later):** `v4_governance_guard.py` used a **static, hand-typed 5-trial blacklist** covering only `clinical_validation/` (`LITHE`, `RA-BEAM`, `AIM`, `DESIRABLE`, `IMAGE`) and never scanned `audit_and_revision/`. Consequently, `MOBILITY` and `ORAL Scan` leaked directly into `V4_EXTERNAL_HOLDOUT_LOCK.json` as *"never-previously-unblinded."*
- **Active `v5` Leakage Trap Prevented:** Even post-`v4`, `RAPID 1`, `SELECT-COMPARE`, and `GO-FORWARD` remained unquarantined, and `OpenRuby3.md` Line 184 explicitly proposed those exact three already-unblinded trials as a *"brand-new third unseen Phase 3 cohort"* for `v5`.

### 4.2 The `C-EARLY` (`NCT01519791`) / `C-OPERA` (`NCT01451203`) Trial-ID & Baseline Chimera
Live ClinicalTrials.gov v2 and PubMed Central (`PMC5264210`) verification revealed that `v4` created a hybrid chimera between two distinct certolizumab pegol trials:
- `NCT01519791` is **`C-EARLY`** (`RA0055 Period 1`, `N = 880`, Emery et al., *Ann Rheum Dis* 2017, `PMID: 27165179`, true baseline **`DAS28-ESR = 6.70`**), whereas true **`C-OPERA`** is **`NCT01451203`** (`CDP870-275-11-001`, `N = 319`, Atsumi et al., *Ann Rheum Dis* 2016, `PMID: 26139005`, baseline **`5.4–5.5`**).
- `v4` labeled `NCT01519791` as `"C-OPERA"`, pulled `C-OPERA` abstracts (`PMID: 31957303`, `28153828`) into its JSON extract, set `step1` baseline to `5.6` (borrowed from `C-OPERA`, `1.1` units too low for `C-EARLY`, distorting blinded remission `56.8%`), and divided `C-EARLY`'s CT.gov Week 52 change (`-3.615`) by `5.6` to fabricate **`64.6%`** instead of **`54.0%`** (`3.615 / 6.70`, a `+10.6%` denominator error!). Both `NCT01519791` (`C-EARLY`) and `NCT01451203` (`C-OPERA`) were permanently Tier-1 quarantined (`test_L9`).

### 4.3 Endpoint Substitutions, Timepoint Mixing, and True Unseen `v4` Failure (`2/4` to `3/4 FAIL`)
Primary-source reconciliation against openFDA labels (`Humira` Table 6, `Kevzara` Tables 4 & 6, `Xeljanz` Table 13) and `PMC2770104` (`AGREE`, Westhovens et al., 2009, `PMID: 19124524`) exposed systematic endpoint substitutions in `v4`'s `step3`:
- `DE019` (`NCT00195702`, Keystone et al., 2004, `PMID: 15146409`): Scored composite mTSS (`96.3%`) instead of pre-registered Erosion (`100.0%` FDA Table 6, shaving `3.7%` error); CT.gov lacked DAS28/remission tables (`23%` in Keystone 2004 is Week 52 **ACR70**, not `DAS28 < 2.6`).
- `MOBILITY`: Scored mTSS (`91.0%`) instead of Erosion (`96.6%`, shaving `5.6%` error) and paired Week 24 remission (`34.1%`) with Week 52 prediction.
- `ORAL Scan`: Substituted composite mTSS (`74.5%`) for both Erosion and JSN, and mixed `DAS28-3(CRP)` (`36.2%`) for inflammation with `DAS28-4(ESR) < 2.6` (`7.2%`) for remission.
- **True Unseen 3-Trial `v4` Verdict (`DE019`, `C-EARLY`, `AGREE`):** Stripping leaked `MOBILITY` and `ORAL Scan` caused `v4` to fail **BOTH structural gates (`2/4 FAIL`)**: Erosion `MAE = 22.3% > 18.0%`, **JSN `MAE = 22.2% > 18.0%`** (leaked `MOBILITY` had falsely rescued JSN to `17.8%`), and Remission correlation collapsed from `r = 0.656` to `r = +0.198` (turning **`3/4 FAIL`** with `MAE = 19.6%`, `r = -0.550` against `C-EARLY`'s primary sustained remission `28.9%`).

![Figure F3: Forensic Leakage Chronology and 177-Trial Permanent Quarantine Registry](figures/figF3_leakage_timeline_and_quarantine_audit.png)
*Figure F3. (A) Chronological forensic reconstruction of the 2026-12-28 leakage chain across `clinical_validation/`, `audit_and_revision/`, `v4_validated_pipeline/`, and the clean `v5` validation. (B) Complete breakdown of the permanent workspace-wide clinical trial quarantine registry (`20` Tier-1 outcome-unblinded + `157` Tier-2 metadata/literature-accessed = `177` NCT IDs + `6` non-NCT cohorts).*

### 4.4 Biophysical, Provenance & Residual Docking Deficiencies in `v4`
1. **Denosumab `30x` $K_d$ Calibration vs. `test_P5` Contradiction (Figure F4B):** `verify_v4_calibration_scale.py` used `Kd = 0.05 nM, Kp = 1.0`, leaving Day-179 trough `90.2%` saturated and producing only `+1.9%` Q3M-vs-Q6M separation (`35.4%` vs. `33.5%`, plus a hardcoded `+ 5.0` inflammation hack), whereas `test_P5` silently substituted `Kd = 1.5 nM` (`30x` weaker) and `eta_oc_diff = 0.90` to manufacture `+36.7%` separation (`71.0%` vs. `34.2%`).
2. **Bisphosphonate Mineral-Anchored Prodrug Physics (Figure F4A):** Exact molar PK (`test_P2`/`test_P3`) demonstrated that non-cleavable amide conjugates produce `0.0 nM` intracellular free warhead, while cleavable small-molecule prodrugs suffer rapid synovial trans-capillary efflux (`t1/2 ~ 37 min`, AUC ratio `< 5x`), failing the `>=10x` GI crypt safety margin.
3. **Post-Hoc `bg_mtx_drop` & `0.0%` Placebo Remission:** Bolting background MTX post-hoc onto `das28_end` left `I(t)` untouched inside the ODEs and predicted `0.0%` placebo remission on all five `v4` trials (vs. `26.8%` in `C-EARLY` and `23.3%` in `AGREE`).
4. **Silent `0.72` Occupancy Cap, `1:1` mAb Partitioning, Linear Osteoclast Drive, Docking & Gate Drift:** `m_pd ~ N(0.72, 0.26)` silently capped saturating occupancy; `Kp_syn = 1.0` ignored IgG sieving; linear `(0.15 + 0.85 I)` osteoclast drive structurally under-predicted focal erosion arrest; `v4_rigorous_docking.py` lacked pH 7.4 ligand protonation, omitted sidechain `HD` on Lys/Arg/Asn/Gln/Trp/His, placed Ser/Thr/Tyr `HG` collinearly at `180°`, and used element-only Hungarian RMSD; and `step3` wrote `"regression_test_count": 22` while `V4_VALIDATION_GATE_STATUS.json` was hand-edited to `25`.

![Figure F4: Biophysical Falsification of Mineral Prodrugs and Resolution of v4 Denosumab 30x Kd Contradiction](figures/figF4_mineral_prodrug_and_denosumab_audit.png)
*Figure F4. (A) Exact mass-conserving PK trajectories confirming `0.0 nM` intracellular free drug for non-cleavable bisphosphonate amides and `< 5x` synovial/systemic AUC ratio for cleavable small-molecule prodrugs. (B) Resolution of `v4`'s `30x` Denosumab $K_d$ contradiction via `v5`'s unified physiological PK/PD (`Kd = 0.28 nM`, `Kp_syn = 0.25`), matching both `DESIRABLE` and `test_P5` simultaneously.*

---

## 5. Failure-to-Design Traceability: How Falsification Engineered `v5`

Every falsified defect documented above directly motivated a concrete mathematical fix, programmatic governance rule, or automated regression test in the validated `v5` pipeline (*OpenRubyPaperOfficial*):

| Falsified Failure Mode (`v1`–`v4`) | Root Cause Diagnosed | Architectural / Governance Correction in `v5` | Automated Test Enforcing Fix |
| :--- | :--- | :--- | :--- |
| `D_local <= 2.5` shielding & `1/sys_leak` (`v1`–`v3`) | Non-conserving PK & state clipping | Exact 4-compartment molar PK (`Σ dA/dt ≡ 0`), zero `np.clip` in RHS, true trapezoidal AUC | `test_M2`, `test_M3`, `test_M4` |
| Untreated baseline drift (`v1`–`v3`) | Unbalanced baseline ODE constants | Exact analytical baseline stationarity (`max drift < 10⁻⁹` over 3 years) | `test_M1`, `test_M5`, `test_M6` |
| `v4` Denosumab `30x` $K_d$ cheat & `1:1` mAb PK | Missing IgG endothelial sieving | Physiological IgG $K_{p,\text{syn}} = 0.25$ + unified PBMC RANKL $K_d = 0.28\text{ nM}$ | `test_M4`, `test_P4`, `test_P5` |
| `v4` `0.0%` placebo remission & `22.3%` Erosion FAIL | Post-hoc `bg_mtx` + linear OC drive | ODE-integrated population MTX (`η_bg`), cooperative Hill OC (`n=2.2`), blunted `r_form` | `test_P6` + `v5` 4/4 external PASS |
| `DAS28-ESR` vs. `DAS28-CRP` remission bias (`v2`/`v4`) | Uncalibrated scale offset | Published $+0.40$ ESR-vs-CRP floor offset from pre-registered trial scale | `v5` Remission `MAE = 11.5%` |
| `MOBILITY` / `ORAL Scan` leak & `C-EARLY`/`C-OPERA` chimera | Static 5-trial blacklist & unverified IDs | **177-trial Permanent Quarantine Registry** + live dynamic workspace NCT scanner | `test_L1`–`test_L6` (`v5`), `test_L6`–`test_L9` (`v4`) |
| `TORSDOF=0` / `HD=0` docking collapse & remaining `v4` docking gaps | Rigid ligands, missing pH 7.4 & polar H | `discovery_unlocked` held `False` until full pH 7.4 + polar-H + isomorphic RMSD docking fix | `test_L5` (`v5`), `test_D1`–`test_D7` (`v4`) |

---

## 6. References (100% Live-Verified via NCBI PubMed)

1. Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. *J Comput Chem*. 2010;31:455–461. `PMID: 19499576`.
2. Clarke PA et al. Assessing the mechanism and therapeutic potential of modulators of the human Mediator complex-associated protein kinases. *Elife*. 2016;5:e20722. `PMID: 27935476`.
3. Cohen SB et al. Denosumab treatment effects on structural damage, bone mineral density, and bone turnover in rheumatoid arthritis: a twelve-month, multicenter, randomized, double-blind, placebo-controlled, phase II clinical trial. *Arthritis Rheum*. 2008;58:1299–1309. `PMID: 18438830`.
4. Morgan AW et al. The shared epitope hypothesis in rheumatoid arthritis: evaluation of alternative classification criteria in a large UK Caucasian cohort. *Arthritis Rheum*. 2008;58:1275–1283. `PMID: 18438843` *(documented erroneous citation target in Papers 1 & 2)*.
5. McDonald MM et al. Osteoclasts recycle via osteomorphs during RANKL-stimulated bone resorption. *Cell*. 2021;184:1330–1347. `PMID: 33636130`.
6. Amirhosseini M et al. Cyclin-dependent kinase 8/19 inhibition suppresses osteoclastogenesis by downregulating RANK and promotes osteoblast mineralization and cancellous bone healing. *J Cell Physiol*. 2019;234:16503–16516. `PMID: 30793301`.
7. Yang Y et al. Synthesis, characterization and biodistribution studies of (125)I-radioiodinated di-bisphosphonate-PEG-salmon calcitonin conjugates. *Pharm Res*. 2014;31:1146–1157. `PMID: 24357414`.
8. Yang Y et al. Bone-targeting parathyroid hormone conjugates outperform unmodified PTH in the treatment of osteoporosis. *Drug Deliv Transl Res*. 2017;7:369–380. `PMID: 28721611`.
9. Yin G et al. Pim-2/mTORC1 Pathway Shapes Inflammatory Capacity in Rheumatoid Arthritis Synovial Cells Exposed to Lipid Peroxidations. *Biomed Res Int*. 2015;2015:240210. `PMID: 26064888`.
10. Kang X et al. Neuropeptide Y Acts Directly on Cartilage Homeostasis and Exacerbates Progression of Osteoarthritis Through NPY2R. *J Bone Miner Res*. 2020;35:1375–1384. `PMID: 32101625`.
11. Thorup AS et al. ROR2 blockade as a therapy for osteoarthritis. *Sci Transl Med*. 2020;12:eaax3063. `PMID: 32938794`.
12. Griffiths SC et al. Structure and function of the ROR2 cysteine-rich domain in vertebrate noncanonical WNT5A signaling. *Elife*. 2024;12:RP89894. `PMID: 38780011`.
13. Lawson MA et al. Differences between bisphosphonates in binding affinities for hydroxyapatite. *J Biomed Mater Res B Appl Biomater*. 2010;92:149–155. `PMID: 19904734`.
14. Lawson MA et al. The Pharmacological Profile of a Novel Highly Potent Bisphosphonate, OX14. *J Bone Miner Res*. 2017;32:1860–1869. `PMID: 28337806`.
15. Keystone E et al. Certolizumab pegol plus methotrexate is significantly more effective than placebo plus methotrexate in active rheumatoid arthritis (RAPID 1). *Arthritis Rheum*. 2008;58:3319–3329. `PMID: 18975346`.
16. Fleischmann R et al. Upadacitinib Versus Placebo or Adalimumab in Patients With Rheumatoid Arthritis and an Inadequate Response to Methotrexate (SELECT-COMPARE). *Arthritis Rheumatol*. 2019;71:1788–1800. `PMID: 31287230`.
17. Genovese MC et al. Sarilumab Plus Methotrexate in Patients With Active Rheumatoid Arthritis and Inadequate Response to Methotrexate (MOBILITY). *Arthritis Rheumatol*. 2015;67:1424–1437. `PMID: 25733246`.
18. van der Heijde D et al. Tofacitinib (CP-690,550) in patients with rheumatoid arthritis receiving methotrexate: twelve-month data from a twenty-four-month phase III randomized radiographic study (ORAL Scan). *Arthritis Rheum*. 2013;65:559–570. `PMID: 23348607`.
19. Keystone EC et al. Golimumab, a human antibody to tumour necrosis factor alpha given by monthly subcutaneous injections, in active rheumatoid arthritis despite methotrexate therapy (GO-FORWARD). *Ann Rheum Dis*. 2009;68:789–796. `PMID: 19066176`.
20. Keystone EC et al. Radiographic, clinical, and functional outcomes of treatment with adalimumab in patients with active rheumatoid arthritis receiving concomitant methotrexate therapy (DE019). *Arthritis Rheum*. 2004;50:1400–1411. `PMID: 15146409`.
21. Emery P et al. Certolizumab pegol in combination with dose-optimised methotrexate in DMARD-naïve patients with early, active rheumatoid arthritis with poor prognostic factors: 1-year results from C-EARLY. *Ann Rheum Dis*. 2017;76:96–104. `PMID: 27165179`.
22. Atsumi T et al. The first double-blind, randomised, parallel-group certolizumab pegol study in methotrexate-naive early rheumatoid arthritis patients with poor prognostic factors, C-OPERA. *Ann Rheum Dis*. 2016;75:75–83. `PMID: 26139005`.
23. Westhovens R et al. Clinical efficacy and safety of abatacept in methotrexate-naive patients with early rheumatoid arthritis and poor prognostic factors (AGREE). *Ann Rheum Dis*. 2009;68:1870–1877. `PMID: 19124524`.
