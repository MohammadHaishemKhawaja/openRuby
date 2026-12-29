# Scientific Dossier FP-DN02: *De Novo* Peripherally-Restricted Bone-Homing `NPY1R` Antagonist (`NVX-Y1R-03`) for Active Bone Regeneration & Chondrocyte Rescue

> [!IMPORTANT]
> **Computational & Experimental Provenance:** All molecular structures, docking scores, and QSP trajectories in this dossier are ***in silico* computational outputs** requiring wet-lab synthesis and experimental validation. `NVX-Y1R-03` is a brand-new *de novo* chemical entity verified to have **0 exact hits** in PubChem (118M+ compounds).

## 1. Therapeutic Hypothesis & Biological Mechanism
- **Target:** Human Neuropeptide Y Receptor Type 1 (**NPY1R**, UniProt `P25929`).
- **RA Resolution Pillar:** Active subchondral bone regeneration + osteoclast impairment + articular cartilage autophagy rescue.
- **First-Principles Rationale:** Current bone-anabolic therapies fail in RA: anti-sclerostin (`romosozumab`) carries a cardiovascular calcification boxed warning, `PTH1R` (`teriparatide`) carries osteosarcoma/hypercalcemia limits, and `EP2` agonism exacerbates synovial inflammation/pain. In contrast, peripheral osteoblast/joint `NPY1R` blockade delivers a **four-way synergistic profile** backed by live-verified primary literature:
  1. **Active Trabecular & Cortical Bone Regeneration:** *Lee NJ et al.* (2011) **Bone** 48:461–467 (`PMID: 21040809`) and *Sousa DM, Baldock PA et al.* (2012) **Bone** 51:8–16 (`PMID: 22484690`) proved that osteoblast-specific *Npy1r* deletion and peripheral `NPY1R` antagonism robustly increase osteoblast bone formation and bone mass without hypothalamic CNS effects.
  2. **Uncoupled Osteoclast Impairment:** *Sousa DM et al.* (2016) **Sci Rep** 6:33470 (`PMID: 27646989`) showed `Y1R` ablation directly impairs osteoclast bone-resorbing activity—preventing resorption-coupled bone loss.
  3. **Chondrocyte Autophagy & Cartilage Rescue:** *Liu S, Wu J, Lin Y et al.* (2025 Nov) **J Orthop Translat** 55:146–158 (`PMID: 41542094`, DOI: `10.1016/j.jot.2025.08.003`) demonstrated that `NPY1R` antagonism alleviates joint cartilage degeneration by restoring chondrocyte autophagy via `PI3K/AKT/mTOR`.
  4. **Favorable Cardiac Profile (Opposite of Sclerostin):** *Huang W et al.* (2026 Nov) **Biochem Pharmacol** 253:118372 (`PMID: 42612877`) showed `NPY1R/JAK2/STAT3` drives myocardial fibrosis—indicating peripheral `NPY1R` blockade is potentially cardioprotective rather than cardiotoxic.
- **Clinical & IP Originality:** **0 clinical trials** in RA or bone erosion on ClinicalTrials.gov (`CT=0`). Legacy 1998 tool probes (`BIBO3304`) are high-HBD (`6 HBD`) peptidomimetic argininamides with poor oral PK and zero bone-targeting chemistry.

## 2. *De Novo* Molecular Design & Structural Biophysics
- **Compound Code:** `NVX-Y1R-03` (**Not an existing molecule** — brand-new non-peptidic tetrahydroisoquinoline-indazole-fluorobenzoate engineered for the `5ZBQ` orthosteric pocket).
- **Canonical SMILES:** `N#Cc1ccc2c(c1)n(Cc1ccc(C(=O)O)c(F)c1)nc2C(=O)N1CCc2ccc(F)cc2C1`
- **PubChem Novelty Audit (Live PUG-REST):** **0 exact hits** in PubChem (118M+ compounds).
- **RDKit Medicinal Chemistry Profile:**
  - Formula: `C26H18F2N4O3` | MW: **`472.45 Da`** | cLogP: **`4.13`** | TPSA: **`99.22 Å²`** | QED: **`0.482`** | PAINS Alerts: **`0 (False)`**.
  - **Built-In Peripheral Restriction + Bone Affinity:** The ortho-fluoro-benzoic acid cap (`pKa ~3.5`) is >99.9% ionized (anionic) at physiological pH 7.4, strictly blocking blood-brain barrier penetration (avoiding hypothalamic `Y1R` appetite/anxiogenic effects) while coordinating surface $\text{Ca}^{2+}$ on exposed hydroxyapatite at active bone erosion fronts.
- **Experimental Human Structure & 3D Docking (*In Silico*):**
  - **Target PDB:** [5ZBQ.cif](file:///e:/workFolder6/research6_first_principles_ra/structures/5ZBQ.cif) (Human `NPY1R`, `2.70 Å` X-ray).
  - **Off-Target Paralog PDB:** [7DDZ.cif](file:///e:/workFolder6/research6_first_principles_ra/structures/7DDZ.cif) (Human `NPY2R`, `2.80 Å` X-ray).
  - **Docked 3D Pose:** [NVX-Y1R-03_docked_5ZBQ.sdf](file:///e:/workFolder6/research6_first_principles_ra/structures/poses_round2/NVX-Y1R-03_docked_5ZBQ.sdf).
  - **Calculated Binding Energy (Powell 6-DOF Vina-like score):** **`-10.92 kcal/mol`** (`LE = 0.312 kcal/mol/HA`, *in silico* est. $K_i = 10.0\text{ nM}$) in `NPY1R` (`5ZBQ`) vs. **`-9.64 kcal/mol`** in `NPY2R` (`7DDZ`) → **$\Delta\Delta G = +1.28\text{ kcal/mol}$ (`8.7x` *in silico* selectivity over `NPY2R`)**.

## 3. *In Silico* QSP Simulation Outcomes (N=500, 36 Months)
From [qsp_mc500_results.csv](file:///e:/workFolder6/research6_first_principles_ra/simulation/qsp_mc500_results.csv):
- **Monotherapy (Base-Case on SoC TNF-i):** Boosts osteoblast activity to **`163.0%`** of baseline (vs. `61.0%` Denosumab), arrests net bone erosion at M24 (**`+0.58%`**, IQR **`[-2.8%, +3.7%]`** — lower quartile achieves net bone fill), slows cartilage loss (`-3.06` vs. `-4.11` pts), produces **zero M30 rebound (`-11.9%` CTX)**, and maintains a **`5.6x` local-to-systemic safety ratio**.
- **Combined with `NVX-PIM2-02` (Dual De Novo Base-Case):** Achieves **net active bone erosion reversal at M24 (`-3.28%`, IQR `[-6.9%, +0.1%]`) and M36 (`-5.80%`)**, **`199.4%` osteoblast activity**, and **55% less cartilage degradation (`-1.85` pts)**.
- **Worst-Case Sensitivity Sweep:** Monotherapy M24 erosion `+5.48%` (vs. `+7.83%` SoC) — demonstrating that high local osteoblast occupancy and inflammation control are essential to cross from erosion arrest into net bone fill.

## 4. Limitations, Safety Risks & Falsification Criteria
- **Key Safety Risks:** Peripheral vascular `NPY1R` blockade can cause mild vasodilation/orthostatic hypotension (must monitor telemetry BP); any unexpected BBB leakage would perturb hypothalamic feeding/stress circuits; *Chen R et al.* (2020, `PMID: 31987472`) reported NPY stimulated ATDC5 chondrocyte proliferation *in vitro*, so cartilage effects must be confirmed in primary human RA chondrocytes (not transformed cell lines) alongside *Liu et al.* (2025, `PMID: 41542094`).
- **Falsification Criteria (Kill Gates):**
  1. Human `NPY1R` radioligand/cAMP functional $K_i > 50\text{ nM}$ OR selectivity vs. `NPY2R`/`NPY5R` < `15-fold`.
  2. Brain-to-plasma unbound ratio ($K_{p,uu,\text{brain}}$) > `0.05` in rodent PK (peripheral restriction failure).
  3. Failure to increase mineralized bone nodule formation (`Alizarin Red` / `RUNX2` / `P1NP`) in primary human osteoblasts exposed to `TNF-α` (`10 ng/mL`) OR drop in mean arterial pressure `>15 mmHg` in conscious telemetry rats.

## 5. Required Experimental Validation
1. **Synthesis & Analytical QC:** Convergent 4-step indazole-amide coupling & ester hydrolysis to yield `NVX-Y1R-03`.
2. **GPCR Binding & Functional Antagonism:** Human `NPY1R`, `NPY2R`, `NPY4R`, `NPY5R` cAMP Schild regression + `β-arrestin` recruitment.
3. **Peripheral Restriction & Hydroxyapatite Binding:** MDCK-MDR1 efflux + rodent $K_{p,uu,\text{brain}}$ PK + *in vitro* hydroxyapatite mineral-binding isotherm.
4. **Human RA Joint Assays & CIA Micro-CT:** Primary human osteoblast mineralization + human RA chondrocyte autophagy (`LC3-II/p62`, `COL2A1`, `ACAN`) under `IL-1β/TNF-α`, followed by established erosive CIA micro-CT bone-fill quantification.
