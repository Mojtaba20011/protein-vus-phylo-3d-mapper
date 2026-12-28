# Reviewer #2 Hostile Audit & Oral Defense Report (`protein-vus-phylo-3d-mapper`)

> **Audit Lock:** Automated reconciliation via `reconcile_numbers.py` verified **`BLOCKER=0 | MAJOR=0 | MINOR=0`**. All 4 generated `.png` figures were visually inspected (`read_file`) after final layout adjustments. All metrics below are traced directly to raw CSV/JSON outputs in `results/tables/` and `results/audits/`.

---

## 1. Claim-vs-Evidence Deconstruction Table

| Claim | Exact Number Cited | Baseline & Cohort Scope | Verified Against Raw Table / Code? | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| ClinVar VCF streaming & canonical mapping | `4,628,437` records; `13,391` SNVs mapped (`100.0%` match vs. `AF-*-F1-hg38.csv`) | `TP53`, `PTEN`, `BRCA1`, `GRIN2B`, `MSH2` MANE Select CDS | Yes (`ch1_coordinate_forensics_summary.csv`, `01_fetch_and_verify.py`) | **Verified** |
| Chapter 1 coordinate misattribution traps | `82` overlapping-gene + `149` alt-isoform-only calls outside `MANE Select` CDS | `ClinVar` `GENEINFO` & `MC=missense_variant` | Yes (`ch1_coordinate_forensics_summary.csv`) | **Verified** |
| Paralog contamination inflates Shannon entropy (`H1`) | `5/5` genes `ΔH > 0`; mean `ΔH = +0.2366` bits (`GRIN2B +0.353`, `MSH2 +0.339`, `PTEN +0.247`, `TP53 +0.179`, `BRCA1 +0.066`) | Ortholog-clean (`13–16` vertebrate species) vs. paralog-mixed `MAFFT L-INS-i` | Yes (`paralog_conservation_audit.csv`), **however** `M2` (`0.9184`) > `M3` (`0.8732`) in LOGO | **Verified (`FRAGILE` for discrimination)** |
| Over-trimming destroys PI sites & node support (`H2`) | `411 → 224` PI sites (`-45.5%`); `UFBoot 80.83% → 71.44%`; `SH-aLRT 77.86% → 65.61%`; dual-strong `44.4% → 22.2%` | `TP53/TP63/TP73` `IQ-TREE v2.4.0` (`-B 1000 -alrt 1000 -bnni -seed 42`) | Yes (`phylo_trimming_lba_audit.csv`) | **Verified** |
| Distant outgroup inflates tree length (`H2`) | Proximal `8.72` → Distant `MFP` `13.36` (`Dros BL = 4.97`); Distant `Poisson` `5.09` | `Ciona intestinalis` (`Q4H2Z8`) vs. `Drosophila` `p53` (`Q9N6D8`) | Yes (`phylo_trimming_lba_audit.csv`) | **Verified** |
| Experimental `wwPDB` 3D superposition accuracy | `100.0%` sequence identity on all 6 complexes; Kabsch RMSD `0.688–3.035 Å` (mean `1.782 Å`) | `1TUP`, `1D5R`, `1JM7`, `1T29`, `7EU8`, `2O8B` vs. `AlphaFold DB v6` | Yes (`structural_superposition_summary.csv`) | **Verified** |
| Holo `≤6 Å` functional-shell enrichment (`H3`) | Fisher `OR = 3.119`, `p = 5.83e-16` (`P/LP 350/1,018` vs. `B/LB 64/445`) | Resolved residues across all 6 `wwPDB` complexes | Yes (`hypothesis_audit_report.json`) | **Verified** |
| Hallucinated AlphaFold IDR contacts (`H3`) | `65` residues (`48` in `BRCA1`) and `13` benign `B/LB` variants w/ `Cβ ≥ 4` | `pLDDT < 50`, ungated `8.0 Å` monomer contacts (`|i-j| ≥ 3`) | Yes (`structural_traps_audit.csv`) | **Verified** |
| `GRIN2B` transmembrane burial paradox (`H3`) | TM/pore `P/LP` mean `Cβ = 5.50` (`n=32`) vs. globular `P/LP` `6.60` (`n=114`) | `GRIN2B` `ClinVar P/LP` SNVs | Yes (`03_structural_3d_mapping.py` stdout & `fig2` Panel B) | **Verified** |
| Strict `K=5` LOGO `M5` benchmark (`H4`) | `AUROC = 0.9377` (95% CI `0.9279–0.9464`), `AUPRC = 0.9367`, `Brier = 0.1004` | `n = 2,147` (`1,065 P/LP` vs. `1,082 B/LB`); zero fold leakage | Yes (`logo_model_benchmark.csv`, `logo_pairwise_tests.csv`) | **Verified** |
| External `AlphaMissense v6` & VUS triage | `M6 AUROC = 0.9619`; `5,562` VUS triaged (`271` Tier 1, `ρ = 0.7554`) | `AF-*-F1-aa-substitutions.csv`, Tavtigian points excl. `PM2` | Yes (`pipeline_summary_metrics.json`) | **Verified** |

---

## 2. Automated Reconciliation & Code-vs-Prose Findings

- **`reconciliation_audit.json` Severity Counts:** `BLOCKER = 0` | `MAJOR = 0` | `MINOR = 0`.
- **Stale Documentation Scan:** Clean (`0` occurrences of `TBD`, `TODO`, `placeholder`, or draft phrases).
- **Method Parity Scan:** Every statistical step (`MAFFT L-INS-i`, `IQ-TREE v2.4.0` `-m MFP -B 1000 -alrt 1000 -bnni -seed 42`, Kabsch SVD, `pLDDT`/`PAE` gating, `K=5` LOGO L2-regularized logistic regression, paired bootstrap `n_boot=2000`, Tavtigian posterior excl. `PM2`) is literally executed in `src/*.py`.
- **Dependency Pinning:** All 9 Python packages pinned with exact `==` versions in `requirements.txt`.
- **Visual Figure Audit:** All 4 PNGs (`fig1`–`fig4`) inspected via `read_file` after adjusting `fig1` Panel B/C labels and `fig3` Panel C/D horizontal spacing; SVG vector companions verified present for all 4 figures.

---

## 3. Four-Persona Hostile Audit

### Persona 1 — Biostatistician
- **`[MINOR]` Counterintuitive `M2_Paralog_MSA > M3_Clean_Phylo` (`0.9184` vs. `0.8732`, `Δ = -0.0451`):** The pipeline honestly reports this rather than suppressing it, and downgrades `H1` to `FRAGILE` in `hypothesis_audit_report.md`. Root cause: `13–16` vertebrate orthologs saturate near `H = 0` in ultraconserved proteins (`PTEN` mean `H = 0.126`, `GRIN2B` mean `H = 0.121`), whereas ancient paralog alignments add domain-level variance via `gap_frac_paralog` and divergence between conserved functional cores vs. variable linkers. Deepening the ortholog MSA to `100+` species (e.g., `UniRef90`/MMseqs2) is the recommended next step.
- **`[MINOR]` `PTEN` Severe Class Imbalance (`273 P/LP` vs. `10 B/LB`):** Addressed directly via perturbation `P4_Drop_PTEN_Imbalanced` (`AUROC = 0.9351`, `Δ = -0.0026`), confirming the pooled metric is not inflated by `PTEN`.
- **`[MINOR]` Small Fold Count (`K = 5`):** Pooled out-of-fold CIs reflect variant-level bootstrap resampling (`n_boot=2000`); gene-level variance across all human proteomes remains broader than the variant-level CI.

### Persona 2 — Structural & Molecular Biologist
- **`[MINOR]` Static Rigid-Body Snapshots:** Experimental `wwPDB` distances (`d_func_3d_A`) reflect single crystal/Cryo-EM states (e.g., `7EU8` open/inhibited heterotetramer, `2O8B` ADP-bound mismatch clamp) rather than full conformational ensembles or thermodynamic folding `ΔΔG` (`FoldX`/`Rosetta`).
- **`[MINOR]` `AlphaFold` vs. `wwPDB` `Kabsch RMSD` on Multi-Domain Complexes:** While `1TUP` (`0.728 Å`) and `1T29` (`0.688 Å`) are sub-Ångström, `7EU8` (`3.035 Å`) and `2O8B` (`2.500 Å`) reflect genuine inter-domain hinge rearrangements between oligomeric holo complexes and apo monomers.
- **`[MINOR]` `MSH2` Weakest `≤6 Å` Enrichment (`14.1%` vs. `12.6%`):** `MSH2` carries a massive `MSH6` heterodimer interface (`7,447` partner atoms), so broad interface proximity catches benign surface polymorphisms alongside deleterious clamp mutations.

### Persona 3 — Clinical Variant Scientist (`ACMG/AMP`)
- **`[MINOR]` `PM2_Supporting (+1)` Intentionally Excluded:** ClinVar VUS totals (`Tier1 = +4 pts`, `PostP = 0.6752`) explicitly omit `gnomAD v4.1` allele frequency absence (`PM2_Supporting`) and benign cutoffs (`BA1`/`BS1`). No VUS is claimed as clinically upgraded to `LP`/`P` without external population frequency and orthogonal wet-lab assays (`PS3`, e.g., `MAVE`/saturation genome editing).
- **`[MINOR]` Missing Splicing Predictions:** Coding missense features cannot flag cryptic splice-site activation (e.g., `BRCA1` exonic splice enhancers; requires `SpliceAI`).

### Persona 4 — Reproducibility & Software Engineer
- **`[MINOR]` External Portable Binaries:** `MAFFT v7.526` and `IQ-TREE v2.4.0` are invoked dynamically via `BIO_TOOLS_DIR`, `LOCALAPPDATA/bio_tools`, or `PATH` (zero hardcoded user paths), with a companion Linux/HPC Bash script (`src/00_mafft_iqtree_hpc.sh`).
- **`[MINOR]` `scikit-learn 1.10` Deprecation Warning:** `LogisticRegression(C=1.0)` emits a harmless `FutureWarning` (scheduled for removal in `1.14`, recommending `alpha=1/C`).

---

## 4. Citation & Biological Grounding Interrogation

- **Core Methods Grounded:** Tavtigian et al. (2018, 2020) Bayesian ACMG point conversion (`P_prior = 0.10`, `O_PVSt = 350`); Grantham (1974) physico-chemical distance matrix; NCBI `BLOSUM62`; `AlphaFold DB v6` (`pLDDT` + `PAE`) and `AlphaMissense v6` (Cheng et al., 2023); `MAFFT v7.526` (`L-INS-i`); `IQ-TREE v2.4.0` (`ModelFinder` + `UFBoot`/`SH-aLRT`).
- **Exact Structural Provenance:** `1TUP` (`TP53` DBD–DNA–`Zn²⁺`, chain `B` specific DNA-bound subunit), `1D5R` (`PTEN` phosphatase–C2 + `TLA` tartrate + `P-loop H123–R130`), `1JM7` (`BRCA1–BARD1` RING + `Zn²⁺`), `1T29` (`BRCA1` tandem BRCT + `BACH1` phosphopeptide), `7EU8` (`GluN1–GluN2B` NMDA receptor Cryo-EM heterotetramer), `2O8B` (`MutSα` `MSH2–MSH6` + DNA + `ADP`/`Mg²⁺`).
- **Sentinel VUS Sanity Check:** Top prioritized VUS (`TP53 R175C`, `TP53 C277R/W`, `PTEN I122N`, `PTEN G127V`, `BRCA1 C61F`, `BRCA1 R1699P`, `GRIN2B L609P`, `MSH2 G669R`) sit directly at canonical catalytic, zinc-finger, DNA-contact, pore, or ATPase residues and show strong concordance with external `AlphaMissense v6` (`0.73–1.00`).

---

## 5. Anti-Stutter PI / Client Oral Defense Pack

1. **Q: Your paralog-mixed model `M2` (`0.9184`) beat your ortholog-clean model `M3` (`0.8732`). Doesn't that break your Hypothesis `H1`?**
   - *Evidence-Backed Defense:* Yes — and we flagged `H1` honestly as `FRAGILE` in `hypothesis_audit_report.md`. Our data confirm *both* effects simultaneously: paralog mixing always inflates Shannon entropy (`5/5` genes, mean `ΔH = +0.2366` bits, dropping `GRIN2B` rank correlation to `ρ = 0.560`), **and** a shallow `13–16` species vertebrate MSA saturates at `H ≈ 0` for ultraconserved genes (`PTEN`, `GRIN2B`), so adding paralog gap/divergence inadvertently supplies domain-level contrast. Combining clean phylogeny with gated holo-3D structure (`M5 = 0.9377`) decisively beats both `M2` and `M3`.
   - *Honest Limitation:* A deep `100+` species ortholog alignment is needed to isolate pure ortholog conservation without saturation.
2. **Q: Why is `M5` (`0.9377`) lower than `AlphaMissense v6` (`0.9619`)?**
   - *Evidence-Backed Defense:* `AlphaMissense v6` is a massive pretrained protein language/structure neural network trained on millions of sequences and structural contexts, whereas `M5` is a **11-feature white-box logistic model** trained strictly out-of-gene on only `4` genes at a time (`K=5` LOGO). Achieving within `0.0242` AUROC of `AlphaMissense` (`ρ = 0.7554` across `5,562` VUS) with fully interpretable evolutionary and crystallographic features demonstrates strong biological fidelity.
   - *Honest Limitation:* We recommend using `M5` alongside `AlphaMissense`, never as a standalone clinical replacement.
3. **Q: How do you prove there is no residue-numbering off-by-one bug across 6 `wwPDB` files and `ClinVar`?**
   - *Evidence-Backed Defense:* Every gene passed `100.0%` exact sequence identity from genomic exon-spliced `MANE Select CDS` → `UniProt` → `AlphaFold DB v6` → `AF-*-F1-hg38.csv` (`13,391/13,391` SNVs), **and** every experimental `wwPDB` chain matched canonical UniProt `auth_seq_id` at `100.0%` identity (`1TUP` `194/194`, `1D5R` `307/307`, `1JM7` `103/103`, `1T29` `211/211`, `7EU8` `743/743`, `2O8B` `831/831`).
   - *Honest Limitation:* Non-canonical alternatively spliced isoforms are excluded from this MANE-anchored benchmark.
4. **Q: Could `BRCA1`'s 80% IDR or `PTEN`'s `273:10` class imbalance distort your pooled AUROC?**
   - *Evidence-Backed Defense:* We directly tested both counterfactuals: dropping `PTEN` (`P4`) yields `AUROC = 0.9351` (`Δ = -0.0026`); dropping `BRCA1` (`P5`) yields `AUROC = 0.9127` (`Δ = -0.0250`); restricting to `≥2★` ClinVar variants (`P1`) yields `AUROC = 0.9617`.
   - *Honest Limitation:* Generalization to protein families absent from this 5-gene panel (e.g., GPCRs, fibrous collagens) requires an expanded validation cohort.
5. **Q: What is required before reclassifying any of the `271` Tier 1 VUS (`+4 pts`) as `Likely Pathogenic`?**
   - *Evidence-Backed Defense:* Tavtigian `LP` starts at `+6` points (`PostP ≥ 0.90`). Our pipeline intentionally stops at `+4` (`PostP = 0.6752`) because it omits `PM2_Supporting (+1)` (`gnomAD v4.1` rarity), segregation (`PP1`), de novo (`PS2`/`PM6`), and functional assays (`PS3`, such as `MAVE` / saturation genome editing).
   - *Honest Limitation:* Structural proximity (`PM1`) cannot distinguish conservative tolerated substitutions from destabilizing mutations in flexible loops.

### Human Scientific Judgment Checkpoints
1. **Ortholog Depth vs. Paralog Exclusion:** Should future versions expand vertebrate ortholog sampling from `~15` to `100+` species (`UniRef90`) to eliminate `H ≈ 0` saturation in ultraconserved genes like `PTEN` and `GRIN2B`?
2. **Wet-Lab Assay Selection:** Which `3–5` Tier 1 VUS candidates (`TP53 R175C`, `BRCA1 R1699P`, `PTEN G127V`, `GRIN2B L609P`, `MSH2 G669R`) should be prioritized first for orthogonal functional validation (`MAVE`/electrophysiology/mismatch-repair assay)?
3. **Clinical Integration Scope:** Before clinical deployment, which external data layers (`gnomAD v4.1` for `PM2`/`BA1`/`BS1`, `SpliceAI` for cryptic splicing) are mandatory release gates?
