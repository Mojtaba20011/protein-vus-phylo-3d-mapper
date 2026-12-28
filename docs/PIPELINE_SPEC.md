# Pipeline Specification — `protein-vus-phylo-3d-mapper`

## 1. Execution Stages & Scripts

| Stage | Script | Purpose | Key Outputs |
| :--- | :--- | :--- | :--- |
| **0 (HPC Ref)** | `src/00_mafft_iqtree_hpc.sh` | Companion Linux/HPC Bash reference for `MAFFT L-INS-i`, optional `ClipKIT`, and `IQ-TREE2`. | Reference CLI documentation |
| **1** | `src/01_fetch_and_verify.py` | Downloads & SHA-256 locks UniProt, Ensembl MANE Select, AlphaFold DB v6, AlphaMissense v6, and experimental `wwPDB` `.cif.gz` files; executes Chapter 1 three-layer coordinate translation & audit on `clinvar.vcf.gz`. | `data/raw/download_manifest.json`, `data/processed/clinvar_5gene_missense_canonical.csv`, `results/tables/ch1_coordinate_forensics_summary.csv` |
| **2** | `src/02_msa_phylo_conservation.py` | Runs portable `MAFFT v7.526` (`--localpair --maxiterate 1000`) on clean ortholog and paralog-mixed FASTAs; extracts `IQ-TREE v2.4.0` empirical Bayes ML site rates (`-m MFP --rate -seed 42`); executes the 4-design `TP53/TP63/TP73` phylogenetic LBA and over-trimming stress-test (`-B 1000 -alrt 1000 -bnni -seed 42`). | `data/processed/per_residue_phylo_features.csv`, `results/tables/paralog_conservation_audit.csv`, `results/tables/phylo_trimming_lba_audit.csv` |
| **3** | `src/03_structural_3d_mapping.py` | Parses `AlphaFold DB v6` `.pdb` (`Cα`, `Cβ`, `pLDDT`) and `PAE` JSON; parses experimental `wwPDB` `.cif.gz` files (`1TUP`, `1D5R`, `1JM7`, `1T29`, `7EU8`, `2O8B`) using exact 1-based UniProt `auth_seq_id` mapping (`100.0%` identity across all 6 complexes); runs exact Kabsch SVD 3D superposition and computes minimum heavy-atom `d_func_3d` across all cognate target chains. | `data/processed/per_residue_3d_features.csv`, `results/tables/structural_superposition_summary.csv`, `results/tables/structural_traps_audit.csv` |
| **4** | `src/04_vus_benchmark_triage.py` | Runs strict Leave-One-Gene-Out (`K=5`) L2-regularized logistic regression (`C=1.0, random_state=42, class_weight="balanced"`) comparing `M1–M5` and external `M6` (`AlphaMissense v6`), paired bootstrap delta-AUROC tests (`n_boot=2000, seed=42`), and Bayesian Tavtigian ACMG VUS tiering. | `results/tables/logo_model_benchmark.csv`, `results/tables/logo_pairwise_tests.csv`, `results/tables/per_gene_logo_performance.csv`, `results/tables/clinvar_vus_prioritized_full.csv` |
| **5** | `src/05_generate_figures.py` | Generates 4 publication-grade multi-panel figures (`300 DPI PNG` + vector `SVG`) using the colorblind-safe Okabe-Ito palette. | `results/figures/fig1–fig4.{png,svg}` |
| **6** | `src/06_build_report.py` | Builds the self-contained standalone HTML report with embedded figures and exact verified tables. | `results/report.html` |
| **7** | `src/07_scientific_audit.py` | Executes Layer 1 independent brute-force entropy spot-checks across all 5 genes and Layer 2 6-axis counterfactual perturbation matrix (`P1–P6`). | `results/audits/02_hypothesis_auditor/*` |

---

## 2. Mathematical Formulations

### 2.1 Site-Wise Shannon Entropy & Normalized Conservation
For each human-anchored alignment column `i` containing valid standard amino-acid frequencies `p_{i,a}` (gaps excluded from frequency denominator and tracked separately via `gap_frac`):

$$H_i = -\sum_{a \in \mathcal{A}_{20}} p_{i,a} \log_2(p_{i,a}) \quad [\text{bits}], \qquad C_i = 1 - \frac{H_i}{\log_2(20)}$$

Lower `H_i` (higher `C_i`) indicates stronger purifying selection across vertebrate orthologs. Paralog contamination shift is defined as:

$$\Delta H_i = H_{i,\text{paralog-mixed}} - H_{i,\text{ortholog-clean}}$$

### 2.2 Quality-Gated AlphaFold v6 `Cβ` Contact Number
Given residue `Cβ` coordinates `x_i` (`Cα` proxy for glycine), per-residue `pLDDT_i`, and symmetric `PAE_{ij} = 0.5 * (PAE[i,j] + PAE[j,i])`:

- **Naive monomer contact count (`N_cb_naive`):** number of residue pairs `(i, j)` with `|i - j| >= 3` and `||x_i - x_j||_2 <= 8.0 Å`.
- **Quality-gated contact count (`N_cb_gated`):** restricts contacts to pairs satisfying `pLDDT_i >= 70`, `pLDDT_j >= 70`, and `PAE_{ij} <= 10.0 Å`.

### 2.3 Kabsch SVD Rigid-Body 3D Superposition
Given matched experimental `wwPDB` `Cα` coordinates `P` and canonical `AlphaFold v6` `Cα` coordinates `Q` (centered at `P_0 = P - mean(P)` and `Q_0 = Q - mean(Q)`):

$$H = P_0^\top Q_0 = U \Sigma V^\top, \qquad R = U \,\mathrm{diag}(1, 1, \det(UV^\top))\, V^\top$$

$$\mathrm{RMSD} = \sqrt{\frac{1}{N} \sum_{k=1}^{N} \| (P_k R + t) - Q_k \|_2^2}$$

### 2.4 Tavtigian (2018, 2020) Bayesian ACMG Point System
With prior pathogenicity probability `P_prior = 0.10`, very-strong odds ratio `O_PVSt = 350`, and linear point sum `S` (`PVS = +8`, `PS = +4`, `PM = +2`, `PP = +1`, `BP = -1`, `BS = -4`):

$$\mathrm{Odds}_{\text{Path}} = O_{\text{PVSt}}^{\,S/8}, \qquad \mathrm{PostP} = \frac{\mathrm{Odds}_{\text{Path}} \cdot P_{\text{prior}}}{(1 - P_{\text{prior}}) + \mathrm{Odds}_{\text{Path}} \cdot P_{\text{prior}}}$$

Evidence rules applied without double-counting:
- `PM1 (+2)`: `pLDDT >= 70` **and** `d_func_3d <= 6.0 Å` to a non-self experimental `wwPDB` functional target (DNA, `ZN`, `MG`, `ADP`, `TLA`, catalytic `P-loop`, pore filter/gate, or heterodimeric partner interface).
- `PP3 / BP4`: calibrated from out-of-fold LOGO `M5` probability (`>= 0.85 -> PP3_Mod +2`, `>= 0.65 -> PP3_Sup +1`, `<= 0.15 -> BP4_Mod -2`, `<= 0.30 -> BP4_Sup -1`, otherwise `0`).
- `PM2_Supporting (+1)` is intentionally **excluded** pending external `gnomAD v4.1` lookup.

---

## 3. Reproducibility & Pinning
- Python random seed: `42` across bootstrap resampling, `AdjustText`, and `LogisticRegression`.
- `IQ-TREE2` random seed: `-seed 42` for all gene-level ML rate models and `TP53/TP63/TP73` UFBoot/SH-aLRT trees.
- Exact tested package versions are locked with `==` in `requirements.txt` and `environment.yml`.
- Cryptographic SHA-256 digests and exact byte sizes of all raw files are recorded in `data/raw/download_manifest.json`.
