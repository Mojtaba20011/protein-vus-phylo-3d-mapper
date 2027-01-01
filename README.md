# Protein VUS Phylogenetic and 3D Structural Mapper (v2.0)

![Python](https://img.shields.io/badge/Python-3.14-3776AB?logo=python&logoColor=white)
![License](https://img.shields.io/badge/License-MIT-lightgrey)
![Scope](https://img.shields.io/badge/Scope-Research%20Use%20Only-orange)

> **Interactive Report:** [View Live HTML Report (GitHub Pages)](https://mojtaba20011.github.io/protein-vus-phylo-3d-mapper/) · Local file: [`results/report.html`](./results/report.html)

---

## 1. Project Overview

This repository provides a reproducible, config-driven research pipeline for prioritizing clinical missense Variants of Uncertain Significance (VUS) by combining three-layer genomic coordinate forensics (`GRCh38 -> MANE Select -> UniProt / AlphaFold DB v6`), hash-cached `MAFFT L-INS-i` and `IQ-TREE v2.4.0` phylogenetics, hardened `wwPDB` `mmCIF` parsing with gap-aware `BLOSUM62` alignment, and strictly out-of-gene calibrated modeling.

All outputs are strictly **Research Use Only (Non-Clinical)** and explicitly separate **Predicted Molecular Impact**, **Non-Self Structural Context**, and **Research Priority** from clinical variant classification.

### What this workflow delivers

- **Inputs:** `config/panel_config.json`, ClinVar GRCh38 VCF, Ensembl MANE Select CDS, UniProtKB JSON, AlphaFold DB v6 coordinates/PAE, AlphaMissense v6 reference tables, Ensembl Compara ortholog caches, and 8 experimental `wwPDB` `.cif.gz` complexes (plus optional user CSV/TSV/VCF, `gnomAD v4.1`, and `SpliceAI` lookup TSVs via `src/cli.py`).
- **QC & Scientific Gates:** SHA-256 lockfile verification (`84` raw files), `Paralog-Margin` ortholog filtering, rate-heterogeneous `IQ-TREE2` models (`--mrate G,I+G,R`), insertion-code/modified-AA/occupancy-aware `mmCIF` parsing, non-self decomposed 3D distances (`DNA`, `ligand`, `metal`, `partner`), gene-stratified Cochran-Mantel-Haenszel (`CMH`) enrichment, nested out-of-fold Platt calibration, 3-level bootstrap CIs (variant, residue, gene), and zero ACMG double-counting.
- **Deliverables:** Standalone HTML report (`results/report.html`), 4 publication-grade 300 DPI PNG + vector SVG figures, structured CSV/JSON tables anchored to `results/tables/key_metrics.json`, untouched 2-gene external validation (`VHL`, `MLH1`), and a sample CLI deliverable with ChimeraX `.cxc` script (`results/demo_triage/`).

---

## 2. Biological Question

Automated variant-interpretation workflows frequently treat sequence conservation, multiple sequence alignments (MSAs), and predicted 3D protein coordinates as infallible black boxes. Across clinically important genes, four recurring failure modes distort missense VUS prioritization:

1. **Coordinate Misattribution:** ClinVar `GENEINFO` and `missense_variant` flags include overlapping-gene and alternative-isoform calls outside the canonical `MANE Select` CDS.
2. **Paralog Contamination and Over-Trimming (`H1`, `H2`):** Mixing human out-paralogs into ortholog MSAs inflates site Shannon entropy, while ultra-distant outgroups and aggressive gap trimming (`>=95%` occupancy) distort phylogenetic branch lengths and node support.
3. **AlphaFold IDR Artifacts and Apo-Monomer Blind Spots (`H3`):** Ungated monomer `Cβ` contacts hallucinate buried contacts in disordered regions (`pLDDT < 50`), while missing non-self cofactors (`DNA`, `Zn2+`, `Mg2+`, `ADP`, `TLA`), modified polymer residues (`SEP`, `HYP`), and transmembrane bilayer effects misrepresent local functional environments.
4. **Statistical Confounding and Double-Counting (`H4`):** Pooled enrichment tables suffer from inter-gene confounding, variant-level CIs understate uncertainty across `K=5` genes, and stacking `PM1` onto a structural-evolutionary model counts the same 3D evidence twice.

---

## 3. Dataset

### Primary 5-Gene Multi-Archetype Panel (LOGO Training & Evaluation)

| Gene | UniProt | ENSG / MANE Select | Length (aa) | Structural Archetype | wwPDB Complex(es) | Out-Paralogs Tested |
| :--- | :--- | :--- | ---: | :--- | :--- | :--- |
| **`TP53`** | `P04637` | `ENSG00000141510` / `ENST00000269305` | 393 | DNA-binding `Zn2+` tetrameric TF | `1TUP` (DBD + DNA + `ZN`) | `TP63`, `TP73` |
| **`PTEN`** | `P60484` | `ENSG00000171862` / `ENST00000371953` | 403 | Phosphatase (`P-loop` active site) | `1D5R` (phosphatase/C2 + `TLA`) | `TPTE`, `TPTE2` |
| **`BRCA1`** | `P38398` | `ENSG00000012048` / `ENST00000357654` | 1,863 | `IDR`-rich scaffold (`RING`/`BRCT`) | `1JM7` (`RING-BARD1` + `ZN`), `1T29` (`BRCT` + `BACH1` incl. `SEP`) | `BARD1` |
| **`GRIN2B`** | `Q13224` | `ENSG00000273079` / `ENST00000609686` | 1,484 | Transmembrane NMDA ion channel | `7EU8` (Cryo-EM `GluN1-GluN2B`) | `GRIN2A`, `GRIN2C`, `GRIN2D` |
| **`MSH2`** | `P43246` | `ENSG00000095002` / `ENST00000233146` | 934 | `ATPase` mismatch-repair clamp | `2O8B` (`MutS-alpha` + DNA + `ADP`/`MG`) | `MSH6`, `MSH3` |

### Untouched 2-Gene External Validation Panel (Zero-Shot Evaluation Only)

| Gene | UniProt | ENSG / MANE Select | Length (aa) | wwPDB Complex | ClinVar Mapped | P/LP | B/LB | VUS |
| :--- | :--- | :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| **`VHL`** | `P40337` | `ENSG00000134086` / `ENST00000256474` | 213 | `1LM8` (`pVHL-ElonginB/C` + `HIF-1a` incl. `HYP`) | 790 | 172 | 42 | 373 |
| **`MLH1`** | `P40692` | `ENSG00000076242` / `ENST00000231790` | 756 | `4P7A` (MutL ATPase + `ADP`/`MG`) | 2,349 | 195 | 39 | 1,779 |

---

## 4. Methodology

```mermaid
flowchart LR
    CFG["config/panel_config.json<br/>+ dataset_manifest.lock.json"] --> S1["Stage 01: Fetch, SHA-256 Lock<br/>& Orthology Provenance"]
    S1 --> S2["Stage 02: Hash-Cached MAFFT<br/>+ IQ-TREE2 (--mrate G,I+G,R)"]
    S1 --> S3["Stage 03: Hardened mmCIF<br/>+ BLOSUM62 Semi-Global Align"]
    S2 --> S4["Stage 04: K=5 LOGO + Nested Platt<br/>+ Zero-Double-Count Triage + Ext Val"]
    S3 --> S4
    S4 --> S5["Stage 05: Q1 Figures<br/>(300 DPI PNG + SVG)"]
    S5 --> S6["Stage 06: Tactile Black Report<br/>(results/report.html)"]
    S6 --> S7["Stage 07: CMH Stratification<br/>& Perturbation Audit"]
```

1. **Coordinate Forensics & Orthology Provenance (`src/01_fetch_and_verify.py`):** Exon-spliced `MANE Select CDS` translation verified against UniProt, AlphaFold DB v6, and `AF-*-F1-hg38.csv`. Ortholog FASTAs are audited against `Swiss-Prot`/`TrEMBL`, cached `Ensembl Compara` homologies, and a `BLOSUM62` `Paralog-Margin` guard that drops any sequence closer to a human out-paralog than to the target human protein.
2. **Phylogenetics & Hash-Validated Caching (`src/02_msa_phylo_conservation.py`):** `MAFFT v7.526` (`L-INS-i`) and `IQ-TREE v2.4.0` (`-m MFP --mrate G,I+G,R --rate -seed 42`) compute site Shannon entropy, Jensen-Shannon divergence, and empirical Bayes site rates with zero `NaN`s (forcing rate heterogeneity prevents empty `.rate` files on ultraconserved genes such as `PTEN`). Cache entries are keyed by `SHA-256(input_fasta) + tool_version + cli_args` in `data/processed/tool_run_manifest.json`.
3. **Hardened mmCIF Parsing & Gap-Aware 3D Mapping (`src/03_structural_3d_mapping.py`):** Residue keys include insertion codes `(chain, seq_num, ins_code)`. Modified polymer amino acids (`MSE`, `SEP`, `TPO`, `PTR`, `SEC`, `CSO`, `MLY`, `KCX`, `HYP`, `LLP`) with integer `label_seq_id` are routed into polymer chains before `HETATM` ligand parsing. Alternate conformers are chosen by highest occupancy, and hydrogens are filtered via `type_symbol in {"H", "D"}`. Sequence fallback uses `Bio.Align.PairwiseAligner` (`BLOSUM62`, affine internal gaps, free terminal gaps). Non-self heavy-atom distances are decomposed into `d_dna_A`, `d_ligand_A`, `d_metal_A`, and `d_partner_A`. Curated self-chain motif ranges are stored as boolean flags only, removing covalent `1.33 Å` artifacts.
4. **Strict LOGO Benchmarking, Nested Calibration & Zero-Double-Counting Triage (`src/04_vus_benchmark_triage.py`):** Five white-box logistic models (`M1` through `M5`) and external `AlphaMissense v6` (`M6`) are evaluated under strict `K=5` Leave-One-Gene-Out (`LOGO`) cross-validation with nested inner-LOGO Platt scaling (and Isotonic comparison). Uncertainty is reported at three levels: variant bootstrap, residue-cluster bootstrap, and `K=5` gene-cluster bootstrap (`n_boot=2000`, two-sided floor `<= 0.0010`). Every VUS in gene `G` is scored strictly out-of-fold by the model trained without gene `G`. Primary `Research Priority Tiers` combine calibrated `M5` with non-additive structural context without stacking `PM1` points onto `M5`; exploratory evolutionary-only points come exclusively from `M3_Clean_Phylo` (zero structural features) mapped via empirical `LR+`/`LR-` bands.
5. **Stratified Enrichment & Hypothesis Audit (`src/07_scientific_audit.py`):** Per-gene Fisher exact tests, Cochran-Mantel-Haenszel (`CMH`) stratified odds ratios, Breslow-Day homogeneity tests, Leave-One-Gene-Out sensitivity, and residue-collapsed sensitivity evaluate both all non-self holo targets (`d_func_3d_A <= 6 Å`) and direct cofactors/DNA/metals (`d_direct_func_A <= 6 Å`).

---

## 5. Tools & Technologies

- **Core Python (`3.14`):** `numpy==2.5.5`, `scipy==1.18.1`, `pandas==3.1.2`, `scikit-learn==1.10.0`, `statsmodels==0.15.0`, `biopython==1.89`, `requests==2.34.2`
- **Visualization:** `matplotlib==3.11.2`, `adjustText==1.4.0` (300 DPI PNG + vector SVG, Okabe-Ito colorblind-safe palette)
- **External Phylogenetics:** `MAFFT v7.526`, `IQ-TREE v2.4.0` (plus HPC companion script `src/00_mafft_iqtree_hpc.sh`)
- **Quality & Delivery:** `pytest`, `ruff`, `src/cli.py` (CSV/TSV/VCF, optional `gnomAD v4.1` and `SpliceAI` TSVs, ChimeraX `.cxc`), `src/reconcile_numbers.py` (SHA-256 lock), `Dockerfile`, GitHub Actions CI & Pages

---

## 6. Results

### Key Verified Metrics

| Metric | Verified Result |
| :--- | :--- |
| ClinVar GRCh38 VCF records streamed | **4,628,437** (`13,391` primary + `3,139` external canonical missense SNVs) |
| Coordinate concordance (`MANE Select` vs. `AF-*-F1-hg38.csv`) | **100.0%** across all 7 genes (caught **82** overlapping-gene + **149** alt-isoform traps) |
| Orthology provenance (`Paralog-Margin` guard) | Excluded **1** ambiguous ortholog (`TP53 P79820`, `margin = -0.0256`); `Ensembl Compara` confirmed **100%** in `BRCA1`, `GRIN2B`, `MSH2`, `MLH1`, **92.9%** in `TP53` |
| `wwPDB` superposition (6 primary complexes) | **100.0% identity**; Kabsch RMSD **0.688–3.035 Å** (mean **1.782 Å**); rescued `SEP` (`1T29`) and `HYP` (`1LM8`) |
| Non-self holo `<=6 Å` enrichment (`CMH` stratified by gene) | **OR = 2.202** (95% CI `1.576–3.077`, `p = 4.11e-06`, Breslow-Day `p = 0.0964`); unstratified pooled **OR = 2.406** |
| Direct cofactor/DNA/metal `<=6 Å` enrichment (`CMH`) | **OR = 4.716** (95% CI `2.750–8.086`, `p = 1.85e-09`); `MSH2` rises to `OR = 2.506` (`p = 0.024`) |
| Hallucinated AlphaFold IDR contacts removed (`pLDDT < 50`, `Cβ >= 4`) | **65 residues** (`48` in `BRCA1`) affecting **13 benign `B/LB` variants** |
| Strict `K=5` LOGO `AUROC` (`M5_Gated_Phylo_Holo3D`, `n=2,147`) | **0.9176** (var CI `0.9057–0.9281`; gene-cluster CI `0.8498–0.9549`; macro **0.9367**) |
| `M5` nested Platt calibration (pooled `K=5` OOF) | Brier **0.1317** (raw `0.1189`), 10-bin ECE **0.0379** (raw `0.0489`), slope **0.9265** |
| Untouched external validation (`VHL` + `MLH1`, `n=448`) | `M5` **AUROC = 0.8899** (`0.8522–0.9235`, Brier `0.1537`, ECE `0.2318`) vs. `M6` **0.9422** |
| Primary ClinVar VUS triaged (`n=5,562`, strict OOF LOGO) | **135** Tier 1 (`2.4%`), **1,536** Tier 2 (`27.6%`), **1,313** Tier 3 (`23.6%`), **2,578** Tier 4 (`46.4%`); Spearman **ρ = 0.7031** vs. `AlphaMissense v6` |

### Key Figures (300 DPI PNG + vector SVG)

![Phylogenetic LBA and Paralog Audit](results/figures/fig1_phylo_lba_paralog_audit.png)
![AlphaFold PAE vs wwPDB Traps](results/figures/fig2_alphafold_pae_vs_wwpdb_traps.png)
![LOGO Benchmark, Calibration, and External Validation](results/figures/fig3_logo_benchmark_and_ablation.png)
![Zero-Double-Counting Research Priority Triage](results/figures/fig4_clinical_vus_3d_phylo_triage.png)

### Notable Findings and Pitfalls Caught

1. **Paralog contamination vs. classification (`H1` verdict: `FRAGILE`).** Adding human out-paralogs inflated site Shannon entropy in all 5 primary genes (mean `ΔH = +0.2401` bits). However, in pooled LOGO classification `M3_Clean_Phylo` (`0.8371`) scored below `M2_Paralog_MSA` (`0.9177`, `Δ = -0.0806`, paired bootstrap `p = 0.001`, floor `<= 0.0010`) because shallow `13–16` species vertebrate panels saturate near `H = 0` in ultraconserved proteins (`PTEN`, `GRIN2B`). Paralog removal should therefore be interpreted as improving site-level evolutionary specificity, not as a universal classifier gain.
2. **Direct cofactors vs. broad partner interfaces.** Separating `DNA`, `ligand`, and `metal` distances (`d_direct_func_A`) from massive heterodimer interfaces (`MSH6` in `2O8B`) doubles the gene-stratified enrichment (`CMH OR = 4.716` vs. `2.202`).
3. **Removing false self-motif artifacts and `PTEN` missing rates.** Fixing `PTEN ml_rate` (`VT+G4`, `0` NaNs) and removing the `1.33 Å` self-chain motif peptide-bond artifact lowered `M5` from an inflated `0.9377` to an honest `0.9176` pooled (`0.9367` macro) and reduced Tier 1 VUS from `271` to `135` genuinely corroborated high-priority candidates.

---

## 7. Limitations

This section explicitly separates **computational data analysis** from **scientific or clinical conclusions**.

### Computational Analysis Limitations

- **Small Training Panel (`K = 5` Genes):** Although structurally diverse, 5 training genes yield wide gene-cluster uncertainty (`0.8498–0.9549` for `M5`) and cannot guarantee calibration across every human protein family (e.g., GPCRs, collagens, antibodies).
- **Prevalence Shift & Per-Gene Calibration:** While pooled `ECE` improved under nested Platt scaling (`0.0489 -> 0.0379`), per-gene calibration degrades when class prevalence diverges sharply (`MSH2`: `0.329` observed vs. `0.635` predicted; `PTEN`: `0.965` observed vs. `0.660` predicted; external `VHL + MLH1`: `0.819` prevalence, `ECE = 0.2318`).
- **Offline Data Scope:** `gnomAD v4.1` allele frequencies (`PM2_Supporting`, `BA1`, `BS1`) and `SpliceAI` cryptic-splice predictions are not queried automatically offline; `src/cli.py` supports user-supplied TSV files for both.
- **Static Rigid-Body Snapshots & Shallow Ortholog Depth:** Single crystal/Cryo-EM states do not capture conformational ensembles, protein-folding `ΔΔG`, or post-translational modifications. Shallow `13–16` species alignments saturate in ultraconserved genes.

### Scientific & Clinical Boundary

- **ClinVar Ascertainment Bias:** Labeled `P/LP` and `B/LB` counts reflect clinical submission bias (most starkly `PTEN`: `273 P/LP` vs. `10 B/LB`). High classification AUROC on ClinVar does not equate to unbiased population penetrance.
- **No Disease-Mechanism Stratification:** The model predicts general molecular disruption rather than disease-specific mechanisms (e.g., `GRIN2B` gain-of-function vs. tumor-suppressor loss-of-function).
- **Research Use Only:** A Tier 1 research priority score is **not** a clinical `Likely Pathogenic` or `Pathogenic` classification. Clinical reporting requires independent population rarity, splicing review, family segregation, de novo evidence, and validated functional assays (`PS3`, e.g., MAVE/electrophysiology).

---

## 8. Reproducibility

- **Cryptographic Input Lock:** `config/dataset_manifest.lock.json` locks `SHA-256` and exact byte sizes for all **84** raw inputs.
- **Hash-Validated Tool Cache:** `data/processed/tool_run_manifest.json` records `SHA-256` input digests, tool versions, exact arguments, and `MAFFT` execution mode (`L-INS-i` vs. `auto_fallback`).
- **Single Source of Truth & Audit Lock:** All prose and report metrics map to `results/tables/key_metrics.json` and are verified by `src/reconcile_numbers.py` (`--verify-lock` runs in GitHub Actions CI).
- **Seeds & Pinning:** Fixed seed `42` across Python bootstrap, logistic models, and `IQ-TREE2`. Exact tested versions are pinned with `==` in `requirements.txt` and `environment.yml`.
- **Container & CI:** `Dockerfile` packages the CLI with `MAFFT` and `IQ-TREE`, and `.github/workflows/ci.yml` runs `ruff check src tests`, `pytest -v`, and `python src/reconcile_numbers.py --verify-lock` on Python `3.14`.

---

## 9. How to Run

### Reproduce the Full Pipeline

```bash
pip install -r requirements.txt
# Ensure MAFFT v7.526 and IQ-TREE v2.4.0 are on PATH or set BIO_TOOLS_DIR
python src/01_fetch_and_verify.py --verify-only   # verifies 84 raw files against SHA-256 lock
python src/02_msa_phylo_conservation.py           # hash-cached MAFFT L-INS-i + IQ-TREE2 (--mrate G,I+G,R)
python src/03_structural_3d_mapping.py            # hardened mmCIF + BLOSUM62 aligner + non-self 3D maps
python src/04_vus_benchmark_triage.py             # K=5 LOGO + nested Platt + external VHL/MLH1 + RUO triage
python src/05_generate_figures.py                 # generates Fig 1-4 (PNG + SVG)
python src/06_build_report.py                     # generates results/report.html
python src/07_scientific_audit.py                 # brute-force spot-checks + CMH + perturbations
```

### General-Purpose CLI (User Variants + Optional Adapters + ChimeraX)

```bash
python -m src.cli score-variants \
    --input tests/fixtures/demo_variants.csv \
    --output results/demo_triage \
    --gnomad-tsv tests/fixtures/demo_gnomad.tsv \
    --spliceai-tsv tests/fixtures/demo_spliceai.tsv \
    --chimerax
```

### Run Lint, Unit Tests, and Reconciliation Lock

```bash
ruff check src tests
pytest -v
python src/reconcile_numbers.py --verify-lock
```

### Documentation

- [Study Design & Falsifiable Hypotheses (`docs/STUDY_DESIGN.md`)](docs/STUDY_DESIGN.md)
- [Pipeline Specification & Equations (`docs/PIPELINE_SPEC.md`)](docs/PIPELINE_SPEC.md)
- [Standalone Interactive HTML Report (`results/report.html`)](results/report.html)
- [Sample CLI Deliverable (`results/demo_triage/structural_interpretation_report.html`)](results/demo_triage/structural_interpretation_report.html)
- [Layer 1 & 2 Hypothesis Audit (`results/audits/02_hypothesis_auditor/hypothesis_audit_report.md`)](results/audits/02_hypothesis_auditor/hypothesis_audit_report.md)
