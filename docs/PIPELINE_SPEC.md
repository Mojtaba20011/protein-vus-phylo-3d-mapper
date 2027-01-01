# Pipeline Specification — `protein-vus-phylo-3d-mapper` (v2.0)

## 1. Execution Stages & Scripts

| Stage | Script | Purpose | Key Outputs |
| :--- | :--- | :--- | :--- |
| **0 (HPC Ref)** | `src/00_mafft_iqtree_hpc.sh` | Companion Linux/HPC Bash reference for `MAFFT L-INS-i` and `IQ-TREE2`. | Reference CLI documentation |
| **1** | `src/01_fetch_and_verify.py` | Config-driven (`config/panel_config.json`) fetch & SHA-256 lock verification (`config/dataset_manifest.lock.json`, `84` files); ClinVar GRCh38 `MANE Select` mapping for 5 primary + 2 external genes; `Ensembl Compara` cache + `BLOSUM62` `Paralog-Margin` ortholog audit. | `data/processed/clinvar_5gene_missense_canonical.csv`, `clinvar_external_missense_canonical.csv`, `results/tables/ortholog_provenance_audit.csv` |
| **2** | `src/02_msa_phylo_conservation.py` | Hash-validated `MAFFT v7.526` (`L-INS-i`) + `IQ-TREE v2.4.0` (`-m MFP --mrate G,I+G,R --rate -seed 42`); fixed Newick terminal-tip regex & IQ-TREE v2.4 PI-site regex; `TP53/TP63/TP73` LBA & over-trimming stress-test. | `data/processed/tool_run_manifest.json`, `per_residue_phylo_features.csv`, `per_residue_phylo_features_external.csv`, `results/tables/phylo_trimming_lba_audit.csv` |
| **3** | `src/03_structural_3d_mapping.py` | Hardened `mmCIF` parser (`(chain, seq_num, ins_code)`, modified polymer AAs before `HETATM` routing, occupancy-based `altloc`, `type_symbol` H/D filter); `Bio.Align.PairwiseAligner` (`BLOSUM62` semi-global); exact Kabsch SVD; non-self decomposed distances (`d_dna_A`, `d_ligand_A`, `d_metal_A`, `d_partner_A`, `d_direct_func_A`, `d_func_3d_A`). | `data/processed/per_residue_3d_features.csv`, `per_residue_3d_features_external.csv`, `results/tables/structural_superposition_summary.csv`, `external_structural_superposition.csv` |
| **4** | `src/04_vus_benchmark_triage.py` | Strict `K=5` LOGO L2-regularized logistic regression (`alpha=1.0`, `class_weight="balanced"`), nested inner-LOGO Platt & Isotonic calibration, 3-level bootstrap CIs (`n_boot=2000`, two-sided floor `<= 0.0010`), empirical `LR+`/`LR-` bands, zero-double-counting Research Priority triage (strictly OOF LOGO for VUS), untouched `VHL`+`MLH1` external validation, SSoT `key_metrics.json`. | `results/tables/key_metrics.json`, `logo_model_benchmark.csv`, `model_calibration_summary.csv`, `model_likelihood_ratios.csv`, `external_validation_summary.csv`, `clinvar_vus_prioritized_full.csv` |
| **5** | `src/05_generate_figures.py` | Generates 4 Okabe-Ito publication figures (`300 DPI PNG` + vector `SVG`) reading all predictions directly from Stage 04 CSVs. | `results/figures/fig1-fig4.{png,svg}` |
| **6** | `src/06_build_report.py` | Builds standalone DocOnce Tactile Black HTML report covering all 5 primary genes, orthology provenance, CMH enrichment, calibration, LRs, and external validation. | `results/report.html` |
| **7** | `src/07_scientific_audit.py` | Layer 1 brute-force Shannon entropy spot-checks + gene-stratified `CMH` / Breslow-Day / residue-collapsed holo enrichment + perturbation matrix (`P1-P7`, `schema_version: "3.0"`). | `results/tables/holo_enrichment_stratified.csv`, `results/audits/02_hypothesis_auditor/*` |
| **CLI** | `src/cli.py` | General-purpose `run-panel` and `score-variants` CLI with optional `gnomAD v4.1` / `SpliceAI` TSV adapters and ChimeraX `.cxc` script export. | `results/demo_triage/*` |
| **Lock** | `src/reconcile_numbers.py` | Cross-checks key numbers across JSON, CSV, `README.md`, and `report.html`, verifies regression invariants, and locks SHA-256 digests (`--verify-lock`). | `results/audits/03_reviewer2_critic/reconciliation_audit.{json,md}` |

---

## 2. Core Mathematical & Statistical Formulations

### 2.1 Site-Wise Shannon Entropy
$$H_i = -\sum_{a \in \mathcal{A}_{20}} p_{i,a} \log_2(p_{i,a}) \quad [\text{bits}], \qquad C_i = 1 - \frac{H_i}{\log_2(20)}$$

### 2.2 Quality-Gated AlphaFold v6 `Cβ` Contacts
Pairs `(i, j)` with `|i - j| >= 3` and `||x_i - x_j||_2 <= 8.0 Å` are retained in `n_cb_gated_8A` only when `pLDDT_i >= 70`, `pLDDT_j >= 70`, and symmetric `PAE_{ij} <= 10.0 Å`.

### 2.3 Kabsch SVD Rigid-Body Superposition
$$H = P_0^\top Q_0 = U \Sigma V^\top, \qquad R = U\,\mathrm{diag}(1, 1, \det(UV^\top))\,V^\top$$

### 2.4 Non-Additive Research Priority Tiers (Zero Double-Counting, RUO)
- **`Tier1_HighPriority_Assay`:** calibrated OOF LOGO `M5 >= 0.85` AND `pLDDT >= 70` AND (`d_direct_func_A <= 6.0` OR `is_uniprot_active_or_binding` OR `in_curated_functional_motif`).
- **`Tier2_Elevated_Molecular_Signal`:** calibrated OOF LOGO `M5 >= 0.65` (not meeting Tier 1 direct functional corroboration).
- **`Tier3_Indeterminate_VUS`:** `0.30 < M5 < 0.65`.
- **`Tier4_Low_Molecular_Signal`:** `M5 <= 0.30`.

Exploratory evolutionary-only points (`exploratory_evo_only_pts`) use strictly `M3_Clean_Phylo` (disjoint from all structural features) with empirical `LR+ >= 4.33 -> +2`, `>= 2.08 -> +1`, `LR- <= 0.48 -> -1`, `<= 0.23 -> -2`.

---

## 3. Reproducibility & Verification Gates
- Random seed: `42` across bootstrap resampling, logistic regression, and `IQ-TREE2`.
- All 9 Python packages pinned with `==` in `requirements.txt` and `environment.yml`.
- CI runs `ruff check src tests`, `pytest -v`, and `python src/reconcile_numbers.py --verify-lock` on Python `3.14`.
