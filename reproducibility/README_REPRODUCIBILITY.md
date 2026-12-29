# OpenRubyRA — Reproducibility & Cryptographic Verification Guide

Run all commands from the root of the `openRubyRA` repository.

## 1. Install Dependencies

```bash
pip install -r requirements.txt
```

## 2. One-Command End-to-End Verification

```bash
python reproducibility/verify_repo.py
```

This verifies:
1. Exact SHA-256 checksums for all `28` tracked simulator, lock, prediction, gate, quarantine, audit, figure, and manuscript files (`reproducibility/CHECKSUMS_SHA256.json`).
2. Preserved gate statuses (`v5`: `external_validation_passed = true`, `discovery_unlocked = false`; `v4`: `external_validation_passed = false`, `discovery_unlocked = false`).
3. Complete permanent clinical trial quarantine registry (`20` Tier-1 + `157` Tier-2 = `177` NCT IDs + `6` non-NCT cohorts).
4. Live-verified NCBI PubMed PMID coverage across both flagship manuscripts (`reproducibility/verified_references_bib.json`, `0` unverified PMIDs).
5. Full `20 / 20` standalone mathematical, pharmacological, and anti-leakage regression suite (`tests/test_v5_pipeline_regression.py`).

## 3. Recompile Publication PDFs Offline from Markdown

Requires Google Chrome or Chromium installed on the system:

```bash
python reproducibility/compile_manuscripts_to_pdf.py
```
