# OpenRubyRA — First-Principles Rheumatoid Arthritis QSP Simulator & Falsification Record

[![v5 External Validation](https://img.shields.io/badge/v5%20Untouched%20Validation-4%2F4%20Gates%20PASSED-16a34a?style=flat-square)](papers/OpenRubyPaperOfficial.md)
[![Unit & Governance Tests](https://img.shields.io/badge/v5%20Regression%20Suite-20%2F20%20OK-2563eb?style=flat-square)](tests/test_v5_pipeline_regression.py)
[![Quarantine Registry](https://img.shields.io/badge/Trial%20Quarantine-177%20NCTs%20Locked-7c3aed?style=flat-square)](governance/PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json)
[![Candidate Discovery Gate](https://img.shields.io/badge/Discovery%20Gate-LOCKED%20(0%20Qualify)-b91c1c?style=flat-square)](simulator/validation/V5_VALIDATION_GATE_STATUS.json)
[![License: MIT](https://img.shields.io/badge/License-MIT-slate.svg?style=flat-square)](LICENSE)

**OpenRubyRA** is an open-science quantitative systems pharmacology (QSP) repository for rheumatoid arthritis (RA) joint destruction, pairing:
1. A **first-principles mechanistic `v5` RA QSP simulator** cryptographically pre-registered and single-shot validated on **five genuinely untouched Phase 3 clinical trials** (`4 / 4` unmodified endpoints passed); and
2. A **complete, unredacted forensic falsification record** preserving every rejected candidate molecule (`Waves 1–6`), failed simulator (`v1`–`v4`), broken AutoDock Vina protocol, citation error, and clinical data-leakage audit.

> [!IMPORTANT]
> **Explicit Negative Qualification Status:** **ZERO** novel small-molecule, peptide, or biologic therapeutic candidates from OpenRuby Waves 1–6 currently qualify under the validated `v5` pipeline. While `v5` passed external clinical validation (`external_validation_passed = true`), `discovery_unlocked` remains programmatically **`false`** pending explicit authorization and remediation of structural docking prerequisites (pH 7.4 ligand protonation, complete receptor polar hydrogens, and graph-isomorphic redocking RMSD).

---

## Read the Manuscripts

| Manuscript | Markdown (Read on GitHub) | Formatted PDF | Summary |
| :--- | :---: | :---: | :--- |
| **Official Validated Paper (`OpenRubyPaperOfficial`)** | [OpenRubyPaperOfficial.md](papers/OpenRubyPaperOfficial.md) | [OpenRubyPaperOfficial.pdf](papers/OpenRubyPaperOfficial.pdf) | Validated `v5` RA QSP equations, IgG endothelial sieving, osteomorph recycling, 5-trial single-shot untouched Phase 3 validation, verified mechanistic hypotheses (`H1`–`H3`), target design envelope, and negative qualification statement. |
| **Companion Falsification Paper (`OpenRubyPaperFalsification`)** | [OpenRubyPaperFalsification.md](papers/OpenRubyPaperFalsification.md) | [OpenRubyPaperFalsification.pdf](papers/OpenRubyPaperFalsification.pdf) | Complete audit of all 8 rejected candidate classes (`NVX-PIM2-02`, `NVX-CDK8-BP01`, `NVX-Y1R-03`, `FINAL_2`, etc.), `TORSDOF=0/HD=0` docking selectivity collapse, 6 live-audited citation errors, `v4` `MOBILITY`/`ORAL Scan` data leakage, `C-EARLY`/`C-OPERA` trial-ID chimera, and failure-to-`v5` traceability. |
| **Historical Papers & Audit Archive** | [papers/archive/README.md](papers/archive/README.md) | — | Preserved unmodified historical drafts (`OpenRubyPaper1.md`, `OpenRubyPaper2.md`, `OpenRuby3.md`), full independent audit reports, and Wave 1–6 dossiers. |

---

## Headline Single-Shot External Validation (`v5` on 5 Genuinely Untouched Phase 3 Trials)

Frozen simulator (`simulator/v5_mechanistic_pkpd_qsp.py`, `SHA-256: 3b150fc74c7d00d445876e746d3bf41a4d1f3b7e4bb43f23730d020ec08fd402`) locked prior to outcome retrieval in [`V5_EXTERNAL_HOLDOUT_LOCK.json`](simulator/validation/V5_EXTERNAL_HOLDOUT_LOCK.json) across five trials (`FUNCTION`, `PREMIER`, `RA-BEGIN`, `REFLEX`, and previously unseen pan-JAK inhibitor `RAJ4` peficitinib) with **zero overlap** against all `172` pre-`v5` quarantined NCT identifiers:

| Pre-Registered Clinical Endpoint | `n` | **`v5` MAE** | Unmodified Gate | RMSE | Signed Bias | Pearson `r` | Spearman `ρ` | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **DAS28 Inflammation Reduction (%)** | `4` | **`4.5%`** | `<= 16.0%` | `4.6%` | `+3.0%` | **`+0.950`** | `+0.800` | **PASS** |
| **Bone Erosion Inhibition vs. Control (%)** | `4` | **`12.2%`** | `<= 18.0%` | `14.6%` | `-4.5%` | `+0.221` | `+0.400` | **PASS** |
| **Cartilage / JSN Inhibition vs. Control (%)** | `4` | **`6.5%`** | `<= 18.0%` | `8.5%` | `-1.2%` | **`+0.958`** | **`+1.000`** | **PASS** |
| **DAS28 < 2.6 Clinical Remission (%)** | `5` | **`11.5%`** | `<= 16.0%` | `13.1%` | `+0.1%` | **`+0.780`** | `+0.300` | **PASS** |

*Immediately upon unblinding, all 5 newly evaluated trials were permanently added to the workspace quarantine registry (`20` Tier-1 outcome-unblinded + `157` Tier-2 metadata-accessed = `177` permanently barred NCT IDs + `6` non-NCT cohorts).*

---

## Visual Overview

### 1. First-Principles `v5` RA Joint QSP Tissue Architecture
![v5 First-Principles RA Joint QSP Architecture](papers/figures/fig1_ra_joint_tissue_architecture.png)

### 2. Single-Shot Blinded External Validation on 5 Untouched Phase 3 Trials
![v5 Single-Shot Untouched Phase 3 External Validation](papers/figures/fig3_v5_untouched_external_validation.png)

### 3. Forensic Audit Progression (`v1`/`v2` → Leaked `v4` → True Unseen `v4` → Validated `v5`)
![Evolution of Clinical Validation Errors Across OpenRuby v1-v5](papers/figures/figF1_evolution_of_failures_v1_to_v5.png)

---

## Quickstart & One-Command Verification

```bash
# 1. Install dependencies (Python 3.10+)
pip install -r requirements.txt

# 2. Run the complete cryptographic, citation, quarantine & 20-test verification suite
python reproducibility/verify_repo.py

# 3. Run the 20-test v5 mathematical, pharmacological & governance suite directly
python -W default -m unittest tests/test_v5_pipeline_regression.py -v
```

`reproducibility/verify_repo.py` verifies:
1. Exact **SHA-256 checksums** across all `28` frozen simulator, lockfile, gate, quarantine, audit, figure, and manuscript files (`reproducibility/CHECKSUMS_SHA256.json`).
2. Gate integrity (`v5`: `external_validation_passed = true`, `discovery_unlocked = false`; `v4`: `external_validation_passed = false`, `discovery_unlocked = false`).
3. Complete `177`-NCT + `6` non-NCT permanent quarantine registry.
4. `100%` live-verified NCBI PubMed coverage across all bibliography PMIDs (`reproducibility/verified_references_bib.json`).
5. All `20 / 20` automated mathematical (`M0`–`M7`), pharmacological (`P1`–`P6`), and anti-leakage governance (`L1`–`L6`) tests.

---

## Repository Layout

```text
openRubyRA/
├── README.md                                 # Project overview & quickstart
├── LICENSE                                   # MIT License
├── CITATION.cff                              # Citation metadata
├── requirements.txt                          # Python dependencies
├── .github/workflows/ci.yml                  # Automated GitHub Actions CI
├── papers/
│   ├── OpenRubyPaperOfficial.md / .pdf       # Official validated v5 manuscript
│   ├── OpenRubyPaperFalsification.md / .pdf  # Companion falsification & audit manuscript
│   ├── figures/                              # All 8 high-resolution 300-DPI PNG figures
│   └── archive/                              # Preserved historical papers (1, 2, 3), audits & dossiers
├── simulator/
│   ├── v5_mechanistic_pkpd_qsp.py            # Frozen v5 mechanistic RA QSP ODE engine (SHA-256 locked)
│   ├── v5_governance_guard.py                # Portable anti-leakage & tamper-detection guard
│   ├── verify_v5_calibration_cohortA.py      # Cohort A drug-class calibration check
│   └── validation/                           # Locked blinded predictions, V5 lockfile, unblinded CT.gov data & scoring scripts
├── governance/
│   ├── PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json  # 177 permanently barred NCTs + 6 cohorts
│   └── PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.csv
├── audit_evidence/
│   ├── v3_calibrated_qsp.py                  # Permanently blocked falsified v3 module
│   ├── v4_mechanistic_pkpd_qsp.py            # Preserved failed v4 simulator & locked gates
│   ├── flexible_vina_reaudit.csv             # Flexible polar-H pH 7.4 Vina selectivity collapse data
│   ├── final2_falsification_ablations.csv    # FINAL_2 single-bug ablation waterfall data
│   └── verified_pmids_audit.json             # Live NCBI PubMed audit of Papers 1 & 2
├── reproducibility/
│   ├── verify_repo.py                        # One-command full repository verifier
│   ├── CHECKSUMS_SHA256.json                 # Cryptographic manifest of tracked artifacts
│   ├── verified_references_bib.json          # 44 live-verified PubMed bibliography records
│   ├── compile_manuscripts_to_pdf.py         # Offline Markdown -> HTML5 -> Chrome Headless PDF compiler
│   └── README_REPRODUCIBILITY.md
└── tests/
    └── test_v5_pipeline_regression.py        # 20-test mechanistic, PK/PD & anti-leakage test suite
```
