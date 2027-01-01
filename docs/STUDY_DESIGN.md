# Study Design — `protein-vus-phylo-3d-mapper` (v2.0)

## 1. Scientific Motivation

Automated clinical variant-interpretation pipelines routinely treat evolutionary conservation scores, multiple sequence alignments (MSAs), and predicted 3D protein coordinates as infallible black boxes. Across real clinical genes, four recurring failure modes silently degrade Variant of Uncertain Significance (VUS) prioritization:

1. **Coordinate Misattribution:** Overlapping-gene `GENEINFO` entries (e.g., `PTEN|KLLN`) and alternative-isoform-only `missense_variant` tags misassign non-coding or non-canonical variants onto MANE Select transcripts.
2. **Paralog Contamination (`H1`):** Mixing human out-paralogs into an ortholog MSA distorts site-wise Shannon entropy; however, conservation specificity and pooled classification AUROC are distinct metrics and must be tested separately.
3. **Phylogenetic Long-Branch Attraction & Over-Trimming (`H2`):** Rooting multi-domain trees with an ultra-distant outgroup (`Drosophila melanogaster` `p53`, `Q9N6D8`) under uniform-rate models or applying aggressive gap trimming (`>=95%` occupancy) discards parsimony-informative sites and distorts branch lengths and node support.
4. **Unfiltered AlphaFold IDR Contacts & Apo-Monomer Blind Spots (`H3`):** Computing naive `Cβ` contact counts across full AlphaFold DB v6 monomers creates false contacts inside disordered regions (`pLDDT < 50`), while omitting non-self cofactors (`Zn2+`, `Mg2+`, `ADP`, `TLA`, `DNA`), modified polymer residues (`SEP`, `HYP`), and heterodimeric partners misses real functional contacts.

---

## 2. Primary 5-Gene Panel & Untouched 2-Gene External Validation Panel

- **Primary Training/LOGO Panel (`K = 5`):** `TP53` (`P04637`, `1TUP`), `PTEN` (`P60484`, `1D5R`), `BRCA1` (`P38398`, `1JM7`/`1T29`), `GRIN2B` (`Q13224`, `7EU8`), `MSH2` (`P43246`, `2O8B`).
- **Untouched External Validation Panel (`2` genes, zero-shot only):** `VHL` (`P40337`, `1LM8`, `214` labeled SNVs: `172 P/LP` vs. `42 B/LB`) and `MLH1` (`P40692`, `4P7A`, `234` labeled SNVs: `195 P/LP` vs. `39 B/LB`).
- **Full machine-readable manifest:** `config/panel_config.json`.

---

## 3. Falsifiable Hypotheses & v2.0 Verdicts

| ID | Exact Claim | Explicit Baseline & Scope | Falsification Criterion |
| :--- | :--- | :--- | :--- |
| **`H1`** | Mixing human out-paralogs into vertebrate ortholog MSAs inflates Shannon entropy (`ΔH > 0`) across all 5 primary genes and degrades or matches clean-phylogeny LOGO classification (`M3 >= M2`). | Ortholog-clean `MAFFT L-INS-i` MSA (`13–16` vertebrate species, paralog-margin filtered) with identical human indexing. | Mark `FRAGILE` if `M3_Clean_Phylo` scores below `M2_Paralog_MSA` in pooled LOGO `AUROC`. |
| **`H2`** | On `TP53/TP63/TP73`, replacing proximal `Ciona intestinalis` (`Q4H2Z8`) with distant `Drosophila` `p53` (`Q9N6D8`) inflates tree length / outgroup branch length, and `>=95%` occupancy trimming destroys PI sites and node support. | Reference `IQ-TREE v2.4.0` tree (`Q.mammal+I+G4`, smart-gap trimming, `-B 1000 -alrt 1000 -bnni -seed 42`). | Reject if outgroup branch length is not inflated or aggressive trimming retains `>=95%` of PI sites without support loss. |
| **`H3`** | Ungated AlphaFold DB v6 `Cβ` contacts create hallucinated IDR contacts (`pLDDT < 50`, `Cβ >= 4`), and non-self `wwPDB` holo proximity (`d_func_3d_A <= 6.0 Å`) enriches `P/LP` over `B/LB` after controlling for gene stratification (`CMH`). | Non-self `wwPDB` heavy-atom distances (`DNA`, `ligand`, `metal`, `partner`); `CMH` stratified across 5 primary genes + Breslow-Day test. | Reject if zero benign IDR variants have `Cβ >= 4` or if `CMH OR <= 1.5` (`p >= 0.05`). |
| **`H4`** | Under strict `K=5` LOGO L2-regularized logistic regression with nested calibration and zero fold leakage, `M5_Gated_Phylo_Holo3D` outperforms `M1`, `M3`, and `M4` and holds `AUROC >= 0.80` across perturbations (`>=2★`, `pLDDT >= 70`, drop-`PTEN`, drop-`BRCA1`) and untouched external validation (`VHL` + `MLH1`). | Out-of-fold pooled `AUROC`, macro-gene `AUROC`, 3-level bootstrap CIs, `Brier`, and `10-bin ECE`. | Reject if `M5` loses to `M3` on `>=2★` variants or drops below `0.80` when excluding `PTEN`/`BRCA1` or on external validation. |

---

## 4. Anti-Leakage & Zero-Double-Counting Architecture

- **Strict OOF Scoring (Including VUS):** Every labeled variant AND every VUS in gene `G` is scored by the LOGO model trained **without gene `G`**.
- **Zero Double-Counting:** `PM1 (+2)` is **never** stacked on top of `M5`. Primary `Research Priority Tiers` combine calibrated OOF `M5` with non-additive `structural_context_summary`. Separate exploratory evolutionary-only points use `M3_Clean_Phylo` (strictly disjoint from all structural features) mapped only via empirical `LR+`/`LR-` bands.
- **White-Box Separation from External Deep Learning:** `AlphaMissense v6` (`M6`) is evaluated strictly as an external reference and never fed into `M1–M5`.

---

## 5. Explicit Untested Space & Research Use Only Boundary

1. **Population Frequency (`gnomAD v4.1`) & Splicing (`SpliceAI`):** Not queried offline; supported as optional user TSV inputs in `src/cli.py`.
2. **Thermodynamic `ΔΔG` & Dynamics:** Static crystal/Cryo-EM coordinates do not model folding free-energy changes or conformational ensembles.
3. **Small Training Panel (`K = 5`) & ClinVar Ascertainment Bias:** Wide gene-cluster CIs and inter-gene prevalence shifts preclude standalone clinical classification.
4. **No Disease-Mechanism Separation:** General molecular impact predictions are distinct from disease-specific mechanisms (`LoF` vs. `GoF`).
