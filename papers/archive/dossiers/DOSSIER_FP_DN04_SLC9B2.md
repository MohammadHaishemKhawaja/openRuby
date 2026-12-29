# Scientific Dossier FP-DN04: *De Novo* Bone-Targeted `SLC9B2` (`NHA2`) Antiporter Blocker (`NVX-NHA2-05`) for Uncoupled Osteoclast Erosion Arrest

> [!WARNING]
> **Honest Biophysics & Safety Audit:** While `NVX-NHA2-05` achieved strong *in silico* binding in the human `SLC9B2/NHA2` cryo-EM structure (`9QUB`, **`-8.19 kcal/mol`**), counter-docking into the human paralog `SLC9A1/NHE1` (`7DSX`) yielded **`-8.31 kcal/mol` (`0.8x` selectivity)** — flagging a **mandatory SAR selectivity redesign gate** before *in vivo* testing. In addition, systemic `NHA2` inhibition carries verified renal blood-pressure (`WNK4-NCC`) and pancreatic β-cell risks.

## 1. Therapeutic Hypothesis & Biological Mechanism
- **Target:** Human Sodium/Hydrogen Exchanger 9B2 (**SLC9B2 / NHA2**, UniProt `Q86UD5`).
- **RA Resolution Pillar:** Preventing osteoclast bone erosion **without causing osteoblast collapse or post-withdrawal rebound**.
- **First-Principles Rationale:** `RANKL` blockade (`Denosumab`) kills osteoclasts outright, which destroys osteoclast-to-osteoblast coupling (`P1NP` drops `>70%`) and triggers a severe post-withdrawal osteomorph rebound (`+62%` CTX). In contrast, blocking osteoclast-enriched `SLC9B2` (`NHA2`) impairs resorptive function while keeping osteoclasts viable to preserve osteoblast coupling:
  - **Live-Verified Primary Evidence:**
    1. *Battaglino RA et al.* (2008 Jan) **Bone** 42:180–192 (`PMID: 17988971`): Identified `NHA-oc/NHA2` as a cation-proton antiporter selectively enriched in osteoclasts.
    2. *Hofstetter W et al.* (2010 Aug) **Bone** 47:331–340 (`PMID: 20441802`): Characterized `NHA2` subcellular localization and osteoclast role *in vitro* and *in vivo*.
    3. *Wang X et al.* (2025 Oct) **Clin Transl Med** 15:e70496 (`PMID: 41115147`): Confirmed `Slc9b2` suppression alleviates pathological osteoclast-driven bone loss.
    4. **Critical Safety Literature:** *Anderegg MA et al.* (2021 Feb) **Kidney Int** 99:350–363 (`PMID: 32956652`) proved renal `NHA2` regulates blood pressure via `WNK4-NCC`.
- **Clinical & IP Originality:** **0 clinical trials** in RA or bone disease on ClinicalTrials.gov (`CT=0`). Legacy tool probe `Phloretin` is a dirty pan-GLUT/flavonoid inhibitor unsuitable for clinical translation.

## 2. *De Novo* Molecular Design & Structural Biophysics
- **Compound Code:** `NVX-NHA2-05` (**Not an existing molecule** — brand-new chromone-hydroxypiperidine-fluorobenzoate designed for the `9QUB` elevator vestibule).
- **Canonical SMILES:** `O=C(O)c1cc(F)cc(C2(O)CCN(c3cc(=O)c4cc(Cl)ccc4o3)CC2)c1`
- **PubChem Novelty Audit (Live PUG-REST):** **0 exact hits** | **0 neighbors at ≥90% 2D Tanimoto similarity**.
- **RDKit Medicinal Chemistry Profile:**
  - Formula: `C21H17ClFNO5` | MW: **`417.82 Da`** | cLogP: **`3.77`** | TPSA: **`90.98 Å²`** | QED: **`0.674`** | PAINS Alerts: **`0 (False)`**.
- **Experimental Human Structure & 3D Docking (*In Silico*):**
  - **Target PDB:** [9QUB.cif](file:///e:/workFolder6/research6_first_principles_ra/structures/9QUB.cif) (Human `SLC9B2/NHA2`, `2.70 Å` cryo-EM; alt: [7B4L.cif](file:///e:/workFolder6/research6_first_principles_ra/structures/7B4L.cif)).
  - **Off-Target Paralog PDB:** [7DSX.cif](file:///e:/workFolder6/research6_first_principles_ra/structures/7DSX.cif) (Human `SLC9A1/NHE1`, `3.50 Å` cryo-EM).
  - **Docked 3D Pose:** [NVX-NHA2-05_docked_9QUB.sdf](file:///e:/workFolder6/research6_first_principles_ra/structures/poses_round2/NVX-NHA2-05_docked_9QUB.sdf).
  - **Calculated Binding Energy:** **`-8.19 kcal/mol`** (`LE = 0.283`) in `NHA2` (`9QUB`) vs. **`-8.31 kcal/mol`** in `NHE1` (`7DSX`) → **`0.8x` selectivity (NEEDS SAR OPTIMIZATION)**. Exploiting the non-conserved `NHA2` lipid-facing cavity (`Trp171`/`Glu215` vs. `NHE1`) via C6-substitution on the chromone ring is the concrete next-round chemistry fix.

## 3. *In Silico* QSP Simulation Outcomes (N=500, 36 Months)
From [qsp_mc500_results.csv](file:///e:/workFolder6/research6_first_principles_ra/simulation/qsp_mc500_results.csv):
- **Base-Case:** Outperforms Denosumab on M24 erosion control (**`+1.59%`** vs. `+2.43%` Denosumab vs. `+7.83%` SoC) while **preserving `104.1%` osteoblast activity** (vs. `61.0%` Denosumab) and **eliminating the M30 post-withdrawal CTX rebound (`-13.7%` vs. `+62.2%` Denosumab)**, keeping M36 erosion at `+6.11%` (vs. `+13.94%` Denosumab).
- **Worst-Case Sensitivity Sweep:** M24 erosion `+5.89%`, M36 `+12.04%` — confirming bone-surface enrichment is mandatory to maintain local occupancy without triggering renal `NHA2` exposure.

## 4. Limitations, Safety Risks & Falsification Criteria
- **Key Safety Risks:** `SLC9A1/NHE1` off-target inhibition (cardiac ischemia/pH homeostasis); systemic renal `NHA2` inhibition causing salt-wasting/blood-pressure shifts (`PMID: 32956652`) or pancreatic β-cell insulin secretion impairment.
- **Falsification Criteria (Kill Gates):**
  1. Failure of Round-3 SAR analogs to achieve **`>=30-fold` selectivity** for human `SLC9B2/NHA2` over `SLC9A1/NHE1` in solid-supported membrane (SSM) electrophysiology.
  2. Bone-to-kidney exposure ratio `<5:1` in rodent tissue-distribution PK, OR fasting glucose/insulin tolerance impairment in 28-day dosing.
  3. Failure to inhibit human primary osteoclast resorption pits (`CTX-I`) by `>=50%` while preserving `>=85%` osteoclast viability (`TRAP+` cell count).

## 5. Required Experimental Validation
1. **Round-3 Selectivity SAR & SSM Electrophysiology:** Synthesize 8–12 C6-chromone analogs of `NVX-NHA2-05` and assay against purified human `NHA2` vs. `NHE1` proteoliposomes (`SURFE2R`).
2. **Human Osteoclast Viability vs. Resorption Assay:** Primary human CD14+ monocyte-derived osteoclasts on bovine bone slices (measuring `CTX-I` drop vs. `TRAP+` viability).
3. **Renal/Metabolic Safety Screen:** Rodent bone-vs.-kidney PK + oral glucose tolerance test (OGTT) + telemetry BP.
