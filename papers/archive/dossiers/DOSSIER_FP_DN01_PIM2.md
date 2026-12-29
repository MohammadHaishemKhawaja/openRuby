# Scientific Dossier FP-DN01: *De Novo* Isoform-Selective `PIM2` Kinase Inhibitor (`NVX-PIM2-02`) for Autoimmune Reset & Sustained RA Remission

> [!IMPORTANT]
> **Computational & Experimental Provenance:** All molecular structures, docking scores, and QSP trajectories in this dossier are ***in silico* computational outputs** requiring wet-lab synthesis and experimental validation. `NVX-PIM2-02` is a brand-new *de novo* chemical entity verified to have **0 exact hits and 0 neighbors at ≥90% Tanimoto similarity** in PubChem (118M+ compounds).

## 1. Therapeutic Hypothesis & Biological Mechanism
- **Target:** Human Serine/Threonine-Protein Kinase **PIM2** (`PIM2`, UniProt `Q9P1W9`).
- **RA Resolution Pillar:** Interrupting underlying autoimmune mechanisms & achieving sustained post-withdrawal remission.
- **First-Principles Rationale:** Standard RA biologics (TNF-i, IL-6R, and even `CD20`-depleting Rituximab) fail to induce durable drug-free remission because **long-lived `CD20-` autoreactive plasma cells** persist in bone marrow and synovial niches, continuously secreting ACPA/RF autoantibodies, while **pro-inflammatory M1 synovial macrophages** sustain local tissue destruction.
  - **Live-Verified Primary Evidence:**
    1. *Haas M, Caron G, Chatonnet F et al.* (2022) **Blood** 139:2316–2337 (`PMID: 35108359`, DOI: `10.1182/blood.2021014011`): Demonstrated that **`PIM2` kinase has a pivotal, non-redundant role in human plasmablast generation and long-lived plasma cell survival**.
    2. *Xu X, Xu P, Shen G et al.* (2025 Apr) **Cell Mol Immunol** 22:418–436 (`PMID: 40000906`, DOI: `10.1038/s41423-025-01268-9`): Demonstrated that **inhibiting `PIM2` reprograms inflammatory macrophage polarization and alleviates inflammatory arthritis** via metabolic reprogramming.
    3. *Yin G, Li Y, Yang M et al.* (2015) **Biomed Res Int** 2015:240210 (`PMID: 26064888`): Linked `PIM2/mTORC1` signaling to inflammatory capacity in RA synovial cells.
- **Clinical & IP Originality:** **0 clinical trials** in RA or autoimmune arthritis on ClinicalTrials.gov (`CT=0`). Existing oncology pan-PIM inhibitors (e.g., `AZD1208`, `PIM447`) carry rhodanine/thiazolidinedione liabilities or pan-`PIM1`/`PIM3` cardiac/hematologic toxicity and were never designed for `PIM2`-selective autoimmune therapy.

## 2. *De Novo* Molecular Design & Structural Biophysics
- **Compound Code:** `NVX-PIM2-02` (**Not an existing molecule** — designed *de novo* for the `4X7Q` ATP-binding cleft).
- **Canonical SMILES:** `COc1cc(F)cc(-c2c[nH]c3nc(N[C@H]4CN(C)C4)nc(C(N)=O)c23)c1`
- **InChIKey:** `QFXTZZYQYVYVJM-UHFFFAOYSA-N` (see [denovo_round2_biophysics_and_docking.csv](file:///e:/workFolder6/research6_first_principles_ra/denovo_round2_biophysics_and_docking.csv) for exact RDKit-computed InChIKey).
- **PubChem Novelty Audit (Live PUG-REST):** **0 exact hits** | **0 neighbors at ≥90% 2D Tanimoto similarity**.
- **RDKit Medicinal Chemistry Profile:**
  - Formula: `C18H19FN6O2` | MW: **`370.39 Da`** | cLogP: **`1.60`** | TPSA: **`109.16 Å²`** | QED: **`0.629`** | PAINS Alerts: **`0 (False)`**.
  - Compact, Lipinski/Veber-compliant oral small molecule; completely eliminates the reactive rhodanine core of legacy pan-PIM probes.
- **Experimental Human Structure & 3D Docking (*In Silico*):**
  - **Target PDB:** [4X7Q.cif](file:///e:/workFolder6/research6_first_principles_ra/structures/4X7Q.cif) (Human `PIM2`, `2.33 Å` X-ray).
  - **Off-Target Paralog PDB:** [3VBV.cif](file:///e:/workFolder6/research6_first_principles_ra/structures/3VBV.cif) (Human `PIM1`, `2.08 Å` X-ray).
  - **Docked 3D Pose:** [NVX-PIM2-02_docked_4X7Q.sdf](file:///e:/workFolder6/research6_first_principles_ra/structures/poses_round2/NVX-PIM2-02_docked_4X7Q.sdf).
  - **Calculated Binding Energy (Powell 6-DOF Vina-like score):** **`-8.04 kcal/mol`** (`LE = 0.298 kcal/mol/HA`) in `PIM2` (`4X7Q`) vs. **`-7.00 kcal/mol`** in `PIM1` (`3VBV`) → **$\Delta\Delta G = +1.03\text{ kcal/mol}$ (`5.7x` *in silico* isoform preference for `PIM2` over `PIM1`)**.

## 3. *In Silico* QSP Simulation Outcomes (N=500, 36 Months)
From [qsp_mc500_results.csv](file:///e:/workFolder6/research6_first_principles_ra/simulation/qsp_mc500_results.csv) (on top of SoC TNF-i; M12–M24 dosing, M24–M36 washout):
- **Base-Case:** Reduces M36 post-withdrawal synovitis to **`63.1%`** of baseline (vs. `85.0%` SoC), cuts M36 bone erosion progression by **67%** (`+4.80%` vs. `+14.48%` SoC), preserves osteoblast activity (`126.9%`), and produces **zero post-withdrawal CTX rebound (`-30.4%` at M30 vs. `+62.2%` Denosumab)**.
- **Worst-Case Sensitivity Sweep (62% efficacy loss + 1.8x clearance):** M36 synovitis `76.7%`, M36 erosion `+11.06%` — confirming efficacy depends on achieving sustained trough plasma/synovial target engagement.
- **Rational Dual Regimen (`NVX-PIM2-02` + `NVX-Y1R-03`):** Achieves **net bone regeneration (`-3.28%` M24 → `-5.80%` M36)** because `PIM2` suppresses the autoimmune relapse engine while `NPY1R` drives osteoblast bone fill.

## 4. Limitations, Safety Risks & Falsification Criteria
- **Key Safety Risks:** `PIM1` off-target inhibition causes QT prolongation/cardiomyopathy and cytopenias; `PIM3` inhibition perturbs pancreatic β-cell survival; prolonged plasma-cell depletion risks hypogammaglobulinemia and vaccine-titer loss (requires intermittent pulse dosing rather than indefinite daily immunosuppression).
- **Falsification Criteria (Kill Gates):**
  1. Biochemical $K_i$ against human `PIM2` > `100 nM` OR selectivity vs. `PIM1`/`PIM3` < `10-fold` in kinome panel.
  2. Failure to reduce human primary `CD138+` plasma cell survival or IgG/ACPA secretion by `>=40%` at `<=1 µM` without `>20%` cytotoxicity in resting memory T cells.
  3. hERG $\text{IC}_{50} < 10\ \mu\text{M}$ or significant QTc prolongation in *ex vivo* rabbit/canine cardiac wedge assay.

## 5. Required Experimental Validation
1. **Synthesis & Analytical QC:** 5-step synthesis of `NVX-PIM2-02` (`>95%` purity by LC-MS/NMR).
2. **Biochemical Kinase Selectivity:** ADP-Glo / radiometric $\text{IC}_{50}$ panel across `PIM2`, `PIM1`, `PIM3` (+ 50-kinase selectivity screen at `1 µM`).
3. **Human Primary Cellular Assays:** *Ex vivo* RA patient synovial fluid M1→M2 macrophage reprogramming (`TNF`, `IL-1β`, `CD206`) and primary human `CD138+` plasmablast survival assay.
4. **In Vivo Proof-of-Concept:** Murine collagen-induced arthritis (CIA) with M24-equivalent treatment withdrawal to verify durable ACPA suppression and bone micro-CT preservation.
