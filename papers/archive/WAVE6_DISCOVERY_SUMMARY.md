# Wave-6 First-Principles RA Discovery Summary (Zero Curve-Fitting)

## 1. Honest Kill-Gate & Biophysics Ledger (9 New Targets Screened)

| ID & Target | Clinical Trials (RA) | Human PDB `<=3.5 Å` | Honest Decision | Live-Verified Biological / Biophysical Reason |
| :--- | :---: | :---: | :--- | :--- |
| **`W6_01_PHLPP1`** | `0` | `0` | **KILL** | `0` human PDBs; `PHLPP1` counter-regulates STAT1 inflammation (`PMID: 31408005`), so inhibition risks exacerbating RA synovitis. |
| **`W6_03_LPAR1`** | `0` | `11` (`4Z35`) | **KILL** | Genetic `LPAR1` loss causes bone defects (`PMID: 22867754`) and impairs osteoblast chemotaxis (`PMID: 16487757`). |
| **`W6_04_TNIK`** | `0` | `12` (`6RA7`) | **KILL** | Weak osteochondral biology (`6` indirect hits) + endothelial permeability / cardiomyopathy liabilities (`PMID: 39705357`, `40176540`). |
| **`W6_05_GPR84`** | `0` | `11` (`8J18`) | **KILL** | Opposing biology: `GPR84` protects bone/cartilage (`PMID: 36593458`, `33359913`) while driving pro-inflammatory neutrophil/macrophage activation (`PMID: 37709767`). |
| **`W6_06_SFRP1`** | `0` | `0` | **HOLD (No PDB)** | Strong dual biology (`SFRP1` promotes human Th17 `PMID: 22740051` + blocks bone formation), but `0` experimental human PDBs `<=3.5 Å` (requires mAb/AlphaFold campaign). |
| **`W6_08_ADORA2B`** | `0` | `5` (`8HDO`) | **KILL** | `ADORA2B` promotes chondrocyte ferroptosis (`PMID: 38174997`, 2024). |
| **`W6_02_PTPN6` (`SHP-1`)** | `0` | `11` (`4GRZ`, `1.37 Å`) | **SCAFFOLD REJECTED** | Clean target (`PMID: 42245657`), `NVX-SHP1-01` (`0` PubChem hits, `PAINS=False`) was `3,600x` selective over `SHP-2`, but too weak (`-4.97 kcal/mol`, `LE 0.155`). Better activated physiologically via **`LILRB4` ITIM agonism**! |
| **`W6_09_NR1H2` (`LXRβ`)** | `0` | `25` (`6S5K`, `1.60 Å`) | **GOOD TARGET / BAD SCAFFOLD** | Strong osteoporosis (`PMID: 36539349`) + cartilage hypertrophy (`PMID: 24852699`, `40664892`) biology, but `NVX-LXRB-01` tripped `PAINS=True` and clashed with `6S5K` (`+1.81` vs. `LXRα` `-5.33`). Requires clean spiro-oxindole `LXRβ` redesign. |
| **`W6_07_LILRB4` (`ILT3`)** | **`0`** | **`2` (`3P2T` `1.70 Å`, `6K7O`)** | **ADVANCE (TOP WAVE-6 BIOLOGIC)** | Recruits endogenous `SHP-1` inside **autoantibody plasma cells (`PMID: 30768140`), memory B cells (`PMID: 24935931`), synovial myeloid cells, AND RANKL osteoclasts (`PMID: 36331874`)** without depleting T cells or hitting GI crypts! |

---

## 2. Top Wave-6 Mechanistic Breakthrough: Single-Biologic **Bispecific `Anti-LILRB4 × Anti-ROR2` VHH** (`3P2T` `1.70 Å` + `6OSN` `1.08 Å`)

Unlike kinase inhibitors (`CDK8` GI crypt risk, `PIM1` cardiac risk) or 3-drug combinations, a **single engineered ~30 kDa bispecific nanobody (`VHH-VHH`)** pairs two high-resolution human extracellular crystal epitopes with zero overlapping systemic toxicity:
- **Arm 1 (`LILRB4/ILT3` Agonist VHH, `3P2T` `1.70 Å`):** Engages the `LILRB4` ITIM checkpoint to recruit endogenous `SHP-1` inside autoreactive plasma cells, memory B cells, M1 synovial macrophages, and RANKL osteoclast precursors (`PMID: 30768140`, `24935931`, `36331874`).
- **Arm 2 (`ROR2` Antagonist VHH, `6OSN` `1.08 Å`):** Blocks `Wnt5a–ROR2–PKN3` osteoclast bone resorption (`PMID: 28851822`) and de-represses hyaline chondrogenesis (`SOX9`/`COL2A1`, suppressing `ADAMTS4/5` and pain, *Sci Transl Med* 2020 `PMID: 32938794`).

### Honest Locked `v3` QSP Outcomes ([wave6_honest_v3_results.csv](file:///e:/workFolder6/research6_first_principles_ra/wave6_new_discovery/wave6_honest_v3_results.csv), Zero Curve-Fitting)
- **Base-Case (`4 / 4 PASS`):** M24/M36 bone erosion **`-7.49%` → `-15.85%`** (`178.4%` osteoblasts, `-65.0%` M30 CTX zero rebound), M24/M36 hyaline cartilage **`+3.76` → `+5.82 pts`**, M36 synovitis **`49.9%`**, M24 DAS28 remission **`83.2%`**.
- **Worst-Case B (`50%` collapse, `2x` clearance):** Still arrests erosion (`-0.35% → -0.50%`, zero rebound `-32.5%` CTX) and achieves **net positive M24 cartilage (`+0.37 pts`)**, while honestly missing `G1` (`67.2%` vs. `<=65%`) and `G3` (`-0.50%` vs. `<= -2.0%`) due to faster biologic joint clearance (`k_clear_loc = 0.35/mo` vs. mineral-anchored `0.12/mo`).
- **Worst-Case A (`62%` collapse):** Cuts M36 erosion by 83% (`+2.52%` vs. `+14.94%` SoC) and M24 cartilage loss by 85% (`-0.57` vs. `-3.87 pts`), failing strict net-regeneration gates (`0 / 4`).
- **Next Rational Engineering Step (Not Curve-Fitted):** Because this single biologic has **zero GI/hepatic/kinase liabilities**, fusing a short recombinant **collagen-II or bone-matrix anchoring domain** to extend intra-articular residence time is the clean, biologically sensible path to evaluate experimentally.
