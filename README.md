# Protein VUS Phylogenetic & 3D Structural Mapper (`protein-vus-phylo-3d-mapper`)

**Integrating Chapter 1 three-layer coordinate forensics (`GRCh38 → MANE Select → UniProt / AlphaFold v6`), `MAFFT L-INS-i` / `IQ-TREE v2.4.0` phylogenetics, `pLDDT`/`PAE`-gated AlphaFold DB v6 geometry, and 6 experimental `wwPDB` holo complexes (`1TUP`, `1D5R`, `1JM7`, `1T29`, `7EU8`, `2O8B`) for transparent clinical VUS triage across 5 diverse disease-gene archetypes (`TP53`, `PTEN`, `BRCA1`, `GRIN2B`, `MSH2`).**

> **Status:** ✅ **Completed** — **13,391 canonical ClinVar missense SNVs** mapped at **100.0% exact concordance** vs. `AlphaFold hg38`, **2,147 balanced benchmark variants** evaluated under strict `K=5` Leave-One-Gene-Out (`LOGO`), and **5,562 real ClinVar VUS** prioritized via Bayesian Tavtigian ACMG tiering. Includes 4 Q1 figures (300 DPI PNG + vector SVG) and a standalone [HTML report](results/report.html).

---

## Key Verified Metrics

| Metric | Verified Result |
| :--- | :--- |
| ClinVar GRCh38 VCF Records Streamed | **4,628,437** (`13,391` canonical missense SNVs mapped across 5 genes) |
| Coordinate Concordance (`MANE Select` vs. `AF-*-F1-hg38.csv`) | **100.0%** across `TP53`, `PTEN`, `BRCA1`, `GRIN2B`, `MSH2` |
| Chapter 1 Coordinate Pitfalls Caught | **82** overlapping-gene traps + **149** alternative-isoform-only traps outside `MANE Select` CDS |
| Experimental `wwPDB` Mapping (`auth_seq_id` + Kabsch SVD) | **100.0% identity** on all 6 complexes; RMSD range **0.688–3.035 Å** (mean **1.782 Å**) |
| Holo `≤6 Å` Functional-Shell Enrichment (Fisher Exact) | **OR = 3.119, p = 5.83e-16** (`P/LP 350/1,018` vs. `B/LB 64/445`) |
| Hallucinated AlphaFold IDR Contacts Eliminated (`pLDDT < 50`, `Cβ ≥ 4`) | **65 residues** (incl. **48** in `BRCA1`) affecting **13 benign `B/LB` variants** |
| Strict `K=5` LOGO `AUROC` (`M5_Gated_Phylo_Holo3D`, `n=2,147`) | **0.9377** (95% CI **0.9279–0.9464**; AUPRC **0.9367**; Brier **0.1004**) |
| External Deep-Learning Reference (`M6_AlphaMissense_Ref`) | **0.9619** (95% CI **0.9533–0.9696**; `M5` vs. `AM` on VUS: Spearman **ρ = 0.7554**) |
| Real ClinVar Missense `VUS` Triaged (`n=5,562`) | **271** Tier 1 (`4.9%`, `+4 pts` excl. `PM2`), **692** Tier 2 (`12.4%`), **2,004** Tier 3 (`36.0%`), **2,595** Tier 4 (`46.7%`) |

---

## Q1 Figures (300 DPI PNG + Vector SVG, Okabe-Ito Palette)

### 1. Phylogenetic LBA / Over-Trimming Stress-Test & Paralog Contamination Audit (`H1`, `H2`)
![Phylogenetic LBA and Paralog Audit](results/figures/fig1_phylo_lba_paralog_audit.png)

### 2. AlphaFold DB v6 `pLDDT`/`PAE` Gating vs. Experimental `wwPDB` Holo Complexes (`H3`)
![AlphaFold PAE vs wwPDB Traps](results/figures/fig2_alphafold_pae_vs_wwpdb_traps.png)

### 3. Strict Leave-One-Gene-Out (`K=5`) Benchmark & Per-Gene Generalization (`H4`)
![LOGO Benchmark and Ablation](results/figures/fig3_logo_benchmark_and_ablation.png)

### 4. Clinical VUS 2D Decision Landscape & Bayesian Tavtigian ACMG Triage
![Clinical VUS 3D-Phylo Triage](results/figures/fig4_clinical_vus_3d_phylo_triage.png)

---

## Biological Pitfalls Caught

1. **Chapter 1 Coordinate Misattribution (`82 + 149` Traps):** Directly trusting `ClinVar` `GENEINFO` and `MC=missense_variant` flags silently injects **82** overlapping-gene variants (e.g., `PTEN|KLLN`: `41`, `MSH2`: `35`, `TP53`: `6`) and **149** alternative-isoform-only calls (`PTEN`: `83`, `MSH2`: `41`, `TP53`: `14`, `BRCA1`: `11`) that lie outside the canonical `MANE Select` CDS.
2. **Chapter 6 Paralog Contamination (`H1` — Nuanced Finding):** Adding human out-paralogs inflated mean site Shannon entropy across **5/5 genes** (mean `ΔH = +0.2366` bits; `GRIN2B +0.353`, `MSH2 +0.339`, `PTEN +0.247`, `TP53 +0.179`, `BRCA1 +0.066` bits), collapsing rank correlation to `ρ = 0.560` in `GRIN2B` and `ρ = 0.602` in `PTEN`. **Honest scientific caveat (`FRAGILE`):** In pooled LOGO classification, `M2_Paralog_MSA` (`0.9184`) actually outperformed `M3_Clean_Phylo` (`0.8732`, `Δ = -0.0451`, paired bootstrap `p < 0.0005`) because shallow vertebrate ortholog panels (`13–16` species) saturate near `H = 0` in ultraconserved genes (`PTEN`, `GRIN2B`), whereas ancient paralog divergence provides extra domain-level variance — proving why **structural gating (`M5 = 0.9377`)** is essential.
3. **Chapter 7 `LBA` Saturation & Aggressive Over-Trimming (`H2`):** On the `TP53/TP63/TP73` family, replacing the proximal chordate outgroup (`Ciona intestinalis`, `Q4H2Z8`) with distant `Drosophila melanogaster` `p53` (`Q9N6D8`) inflated total tree length by **+53%** (`8.72 → 13.36`, `Dros BL = 4.97`), while uncalibrated `-m Poisson` compressed it to `5.09`. Aggressive `≥95%` occupancy trimming destroyed **45.5%** of parsimony-informative sites (`411 → 224`), dropping mean `UFBoot` (`80.83% → 71.44%`), mean `SH-aLRT` (`77.86% → 65.61%`), and halving dual-strong nodes (`44.4% → 22.2%`).
4. **AlphaFold `IDR` Hallucinations & `GRIN2B` Transmembrane Burial Paradox (`H3`):** Unfiltered monomer `Cβ` contacts falsely flagged **65** disordered residues (`pLDDT < 50`, `48` in `BRCA1`) and **13** benign ClinVar `B/LB` variants as buried (`Cβ ≥ 4`). In `GRIN2B`, pathogenic transmembrane/pore variants (`n=32`) show *lower* mean naive aqueous `Cβ` coordination (`5.50`) than globular confident `P/LP` variants (`6.60`, `n=114`) because side chains face lipid bilayer or open ion pore.
5. **High-Priority Sentinel `VUS` Flagged for Functional/MAVE Assay:** Without assuming unverified `gnomAD PM2_Supporting`, `271` ClinVar VUS reached `+4` Tavtigian points (`PM1 + PP3_Mod`), including `TP53 R175C` (`3★`, `4.932 Å` from DNA/Zn), `TP53 C277R/W` (`3.245 Å`), `PTEN I122N` (`1.324 Å` from `TLA`/P-loop), `PTEN G127V` (P-loop), `BRCA1 C61F` (`2.397 Å`, RING Zn²⁺ finger), `BRCA1 R1699P` (`3★`, `2.768 Å` from `BACH1`), `GRIN2B L609P` (`1.334 Å`, pore), and `MSH2 G669R` (`3★`, `1.340 Å`, `ADP`/`Mg²⁺`).

---

## Pipeline Overview

```mermaid
flowchart LR
    S0["Stage 0 (HPC Ref)<br/>src/00_mafft_iqtree_hpc.sh"] -.-> S2
    S1["Stage 1: Fetch & Audit<br/>src/01_fetch_and_verify.py<br/>ClinVar + MANE + AFv6 + wwPDB"] --> S2["Stage 2: MSA & Phylo<br/>src/02_msa_phylo_conservation.py<br/>MAFFT L-INS-i + IQ-TREE v2.4.0"]
    S1 --> S3["Stage 3: 3D Holo Mapping<br/>src/03_structural_3d_mapping.py<br/>pLDDT/PAE + Kabsch SVD"]
    S2 --> S4["Stage 4: LOGO & VUS Triage<br/>src/04_vus_benchmark_triage.py<br/>K=5 LOGO + Tavtigian ACMG"]
    S3 --> S4
    S4 --> S5["Stage 5: Q1 Figures<br/>src/05_generate_figures.py<br/>300 DPI PNG + SVG"]
    S5 --> S6["Stage 6: HTML Report<br/>src/06_build_report.py<br/>results/report.html"]
    S6 --> S7["Stage 7: Scientific Audit<br/>src/07_scientific_audit.py<br/>Layers 1 & 2"]
```

---

## Documentation & Audits

- [Study Design & Falsifiable Hypotheses (`docs/STUDY_DESIGN.md`)](docs/STUDY_DESIGN.md)
- [Pipeline Specification & Equations (`docs/PIPELINE_SPEC.md`)](docs/PIPELINE_SPEC.md)
- [Standalone Interactive HTML Report (`results/report.html`)](results/report.html)
- [Layer 1 & 2 Hypothesis Audit (`results/audits/02_hypothesis_auditor/hypothesis_audit_report.md`)](results/audits/02_hypothesis_auditor/hypothesis_audit_report.md)
- [Layer 4 Reviewer #2 Critic & Oral Defense (`results/audits/03_reviewer2_critic/reviewer2_critic_report.md`)](results/audits/03_reviewer2_critic/reviewer2_critic_report.md)

---

## Quick Start

```bash
pip install -r requirements.txt
# Install portable MAFFT v7.526 & IQ-TREE v2.4.0 (or set BIO_TOOLS_DIR)
python src/01_fetch_and_verify.py --verify-only   # fetches if missing, verifies SHA-256
python src/02_msa_phylo_conservation.py           # MAFFT L-INS-i + IQ-TREE2 ML rates & LBA test
python src/03_structural_3d_mapping.py            # AlphaFold v6 gating + Kabsch wwPDB holo maps
python src/04_vus_benchmark_triage.py             # K=5 LOGO benchmark + Bayesian VUS triage
python src/05_generate_figures.py                 # generates Fig 1–4 (PNG + SVG)
python src/06_build_report.py                     # generates results/report.html
python src/07_scientific_audit.py                 # brute-force spot-checks + perturbation matrix
```

Stage 0 (`src/00_mafft_iqtree_hpc.sh`) provides the companion Linux/HPC Bash workflow.
