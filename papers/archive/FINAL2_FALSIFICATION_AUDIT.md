# Independent Hostile Falsification Audit of `FINAL_2` (`v3_benchmarked_discovery`)

**Date:** December 28, 2026  
**Target Audited:** `FINAL_2: ZOL-NVX-CP-BP02 + NVX-Y1R-03 + Anti-ROR2 VHH (6OSN, 1.08 A)` in [test_final_4of4_worstcase.py](file:///e:/workFolder6/research6_first_principles_ra/v3_benchmarked_discovery/test_final_4of4_worstcase.py), [final_4of4_worstcase_verification.csv](file:///e:/workFolder6/research6_first_principles_ra/v3_benchmarked_discovery/final_4of4_worstcase_verification.csv), [v3_calibrated_qsp.py](file:///e:/workFolder6/research6_first_principles_ra/v3_benchmarked_discovery/v3_calibrated_qsp.py), [dock_w5_vina.py](file:///e:/workFolder6/research6_first_principles_ra/v3_benchmarked_discovery/dock_w5_vina.py), and [V3_BENCHMARKED_WORSTCASE_REPORT.md](file:///e:/workFolder6/research6_first_principles_ra/v3_benchmarked_discovery/V3_BENCHMARKED_WORSTCASE_REPORT.md).

> [!CAUTION]
> **VERDICT: FALSIFIED — DO NOT WRITE A SCIENTIFIC MANUSCRIPT.**  
> `FINAL_2`'s claimed `4 / 4` worst-case pass (`M24 cartilage = +0.15 pts`) collapses completely under **every single independent bug fix** (`0 / 4` when all 5 reintroduced/new simulator bugs are corrected), rests on **two non-existent molecules** (no SMILES for `ZOL-NVX-CP-BP02`, no sequence for `Anti-ROR2 VHH`), misidentifies PDB `6OSN` (an isolated 98-aa ROR2 Kringle monomer, not a VHH), relies on `NVX-PIM2-02` whose `PIM1` selectivity already collapsed to `0.8–1.5x`, violates Paper 1's own `>=10x` GI crypt safety gate in every regime, ignores contradictory `ROR2` osteoblast/human-genetics safety biology, and reintroduces almost every previously audited simulator, docking, and clinical-validation leakage error.

---

## 1. Previously Identified Errors Reintroduced into `v3_benchmarked_discovery` / `FINAL_2`

| Previously Audited Error | Status in `v3_benchmarked_discovery` / `FINAL_2` | Direct Proof |
| :--- | :--- | :--- |
| **1. Artificial `D_local <= 2.5` Ceiling Shielding from Worst-Case Clearance** | **REINTRODUCED & WORSENED** (`v3_calibrated_qsp.py` L85) | With `k_in = 1.8, k_clear_loc = 0.12`, unclipped steady-state `D_local` is `15.0` (Base), `8.33` (Worst-A `1.8x`), and `7.50` (Worst-B/C `2.0x`) — **all clipped to `2.50` (`Hill_occ = 0.8197` identically across all 4 regimes!)**. The `1.8x` and `2.0x` clearance stress tests did literally nothing to steady-state occupancy. |
| **2. Hardcoded `local_to_sys_ratio = 1 / sys_leak` Bug** | **REINTRODUCED VERBATIM** (`v3_calibrated_qsp.py` L165) | Prints `7.1` identically for `FINAL_2` Base and Worst-A (`final_4of4_worstcase_verification.csv` L6–7), ignoring `k_clear_loc` and `worst_case`. Even by its own metric, `FINAL_2` (`7.1x` Base, `4.8x` Worst-B, `4.0x` Worst-C) **fails Paper 1's own `>=10x` GI crypt safety kill gate**. |
| **3. Non-Stationary Untreated Baseline Drift** | **REINTRODUCED VERBATIM** (`v3_calibrated_qsp.py` L92) | Untreated SoC still drifts to `85.0%` M36 synovitis, `-9.2%` M30 CTX, and `5.0%` DAS28 remission with zero drug. |
| **4. Unpaired Random Seeds Across Regimes** | **REINTRODUCED VERBATIM** (`test_final_4of4_worstcase.py` L51–68) | Base (`seed = 42`), Worst-A (`142`), Worst-B (`777`), Worst-C (`999`) use different patient draws. Switching Worst-A to paired `seed = 42` alone shrinks `FINAL_2`'s M24 cartilage margin from `+0.15` to `+0.02 pts`. |
| **5. Broken Rigid-Ligand (`TORSDOF 0`) & Zero-Polar-H (`HD = 0`) Vina Docking** | **REINTRODUCED VERBATIM** (`dock_w5_vina.py` L17) | Imported the broken functions directly from `dock_with_real_vina.py`. Every Wave-5 PDBQT (`NVX-GPR120-01`, `NVX-ROR2-01`, `8G59`, `4PHU`, `4GT4`, `6TU9`) has `BRANCH = 0`, `TORSDOF 0`, receptor `HD = 0`, and `N = 0, NA = 567–1444`. Under flexible polar-H pH 7.4 Vina, `NVX-GPR120-01` shifts by `-3.22 kcal/mol` (`-6.66 → -9.88`, still unselective vs `GPR40/4PHU` `-9.97`, `0.87x`), while `FINAL_2`'s warhead `NVX-PIM2-02` already collapsed to `0.8–1.5x` `PIM2/PIM1` selectivity. |
| **6. Clinical Validation Data Leakage & Leverage Artifacts** | **REINTRODUCED & WORSENED** (`v3_calibrated_qsp.py` L176–180) | (a) Falsely labels `RA-BEAM` & `IMAGE` as *"strictly held out 2 unseen Phase 3 trials ... ZERO data leakage"* even though both were unblinded 29 minutes earlier (`CLINICAL_VALIDATION_REPORT.md`: 2:02:02 AM vs `v3_calibrated_qsp.py`: 2:31:08 AM). (b) **Silently changed `RA-BEAM` observed remission from `15.6%` to `34.0%`** without citation, while keeping W12 inflammation (`39.1%`), W24 radiographic (`67.9%/63.0%`), and guessed `DESIRABLE` `5.0%` inflammation. (c) Ex-`DESIRABLE`, `v3` still has **negative Inflammation correlation (`r = -0.381`)** and **poor Remission (`r = +0.153`, `MAE = 17.5%`; `22.1%` on the leaked "holdout")**. (d) Replaced PK with a single hardcoded scalar fudge factor `trough_eff = 0.62` for `DESIRABLE`. |
| **7. Non-Cleavable HMBP Bioavailability & Unsupported CDK8 LLPC Kill** | **REINTRODUCED & AMPLIFIED** | Still assumes 100% intracellular/synovial/cartilage bioavailability from a bone-mineral bisphosphonate anchor without modeling linker cleavage or GI spillover. |

---

## 2. New Fatal Errors Introduced Specifically in `FINAL_2`

### 2.1 Single-Bug Quantitative Falsification Ablations ([final2_falsification_ablations.csv](file:///e:/workFolder6/research6_first_principles_ra/audit_and_revision/final2_falsification_ablations.csv))
Fixing **any single one** of four independent simulator bugs destroys `FINAL_2`'s Worst-Case A (`62%` drop) pass:

| Single-Bug Ablation on `FINAL_2` (Worst-Case A) | M24 Erosion (%) | M36 Erosion (%) | M24 Cartilage (pts) | M36 Cartilage (pts) | M36 Synovitis (%) | Gates Passed |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`FINAL_2` As-Claimed** (All bugs active, `seed=142`) | `-0.66` | `-4.52` | `+0.15` | `+0.93` | `58.3` | `4 / 4 PASS` |
| **Fix ONLY #1:** Paired seed (`seed=42`) | `-0.89` | `-5.03` | `+0.02` | `+0.72` | `58.2` | `4 / 4` *(0.02 razor margin)* |
| **Fix ONLY #2:** Remove `D_local <= 2.5` shielding (true `1.8x` clearance) | **`+1.82`** | `-0.06` | **`-1.02`** | **`-1.14`** | `64.2` | **`1 / 4 FAIL`** |
| **Fix ONLY #3:** Use docstring Hill (`n=2.2, K=0.52`) instead of hidden code (`n=4.0, K=0.80`) | `-0.89` | `-5.03` | **`-1.14`** | **`-2.08`** | `58.2` | **`3 / 4 FAIL`** |
| **Fix ONLY #4:** Separate PK for oral `NVX-Y1R-03` (`k=0.90/mo`) & IA `Anti-ROR2 VHH` (generous `k=4.0/mo`) | `-0.26` | `-2.91` | **`-0.26`** | **`-0.02`** | `58.2` | **`3 / 4 FAIL`** |
| **Fix ONLY #5:** Stationary baseline (remove untreated drift) | **`+0.96`** | `-2.03` | **`-1.12`** | **`-0.89`** | `54.6` | **`1 / 4 FAIL`** |
| **Fix ALL 5 Simultaneously** *(still assuming 100% cleavable bioavail)* | **`+3.97`** | **`+4.75`** | **`-2.75`** | **`-5.38`** | `63.0` | **`0 / 4 FAIL`** |

### 2.2 Physically Impossible 3-Drug Single-Compartment PK & Parameter Inflation
- `FINAL_2` puts three completely different modalities—a bone-anchored bisphosphonate conjugate (`ZOL-NVX-CP-BP02`), an **oral systemic small molecule (`NVX-Y1R-03`)**, and an **intra-articular 15 kDa nanobody (`Anti-ROR2 VHH`, real joint $t_{1/2} \approx \text{hours}$)**—into **one shared compartment with `k_clear_loc = 0.12 / month` (`t1/2 ~ 5.8 months`)**. That is the sole reason cartilage magically keeps regrowing from `+0.15` (M24) to `+0.93 pts` (M36) **for 12 months after stopping dosing**.
- `FINAL_2` inflates every axis up to the `0.90` ceiling (`pim2_p_kill: 0.87 → 0.89`, `pim2_i_sup: 0.88 → 0.90`, `nha2_oc: 0.65 → 0.80`, `pth2r_cart: 0.68 → 0.89`, `y1r_cart: 0.68 → 0.78`, double-counting `1.67` combined cartilage weight), attributing bone-marrow plasma-cell killing (`+0.02`) and synovitis suppression (`+0.02`) to an intra-articular cartilage VHH.
- **Hidden Docstring vs. Code Discrepancy (`v3_calibrated_qsp.py`):** Docstring (L11–14) documents `I^2.2 / (I^2.2 + 0.52^2.2)` and `DAS28 = 1.45 + 4.35 * I^0.70`, while the actual code (L128–135) uses an extreme **`I^4.0 / (I^4.0 + 0.80^4.0)`** cliff (which slashes Worst-Case cartilage catabolism by 75%) and `DAS28 = 5.80 * I^1.15` (producing an impossible `92.4%` Base-Case remission rate).

### 2.3 Non-Existent Molecules, Misidentified PDB `6OSN`, Misrepresented Citations & Missed `ROR2` Safety Kill Gate
1. **Neither `ZOL-NVX-CP-BP02` nor `Anti-ROR2 VHH` Exists:** Zero SMILES, zero PubChem checks, zero docking for `ZOL-NVX-CP-BP02`; zero amino-acid sequence, CDRs, or docking for `Anti-ROR2 VHH`.
2. **PDB `6OSN` Misidentification (Live RCSB PDB Audit):** `6OSN` is **only a 98-residue isolated human ROR2 Kringle domain monomer** (Entity 1 only) from a *J Biol Chem* 2020 rabbit **antitumor IgG/Fab** oncology paper (`Potent and Selective Antitumor Antibody Targeting a Membrane-Proximal Epitope of ROR2`)—**NOT** a VHH nanobody, **NOT** from *Thorup et al., Sci Transl Med 2020* (`PMID: 32938794`), and **NOT** targeting the N-terminal Cysteine-Rich Domain (`CRD`) where `WNT5A` binds (*eLife* 2024, `PMID: 38780011`).
3. **Misrepresented `k_clear_loc = 0.12 / month` Citations:** `PMID: 19904734` (*Lawson et al., 2010*) measured **FPLC hydroxyapatite column elution times (`22.0 min` for zoledronate)**, and `PMID: 28337806` (*Lawson et al., 2017*) measured rat urinary excretion of `OX14` (an FPPS bisphosphonate)—neither measures a `5.8-month` bioavailable *in vivo* half-life for an intracellular dual-kinase conjugate.
4. **Missed `ROR2` Bidirectional Bone & Human Genetics Kill Gate:** Live PubMed audit reveals **`PMID: 42321745`** (*Cell Commun Signal* 2026: *"ROR2 preserves alveolar bone homeostasis by orchestrating IRAK4-dependent suppression of CXCL8-driven osteolysis"*), **`PMID: 42206237`** (*Drug Des Devel Ther* 2026: `Wnt5a/Ror2/p38 MAPK` protects osteoblasts from ferroptosis), and human `ROR2` loss-of-function causes **Robinow syndrome / Brachydactyly type B1** (`PMID: 38780011`, `38684301`). Wave-4 killed `SENP1` on identical bidirectional bone biology, yet Wave-5 ignored it for `ROR2`.
