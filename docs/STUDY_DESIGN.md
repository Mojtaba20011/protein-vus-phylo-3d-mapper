# Study Design — `protein-vus-phylo-3d-mapper`

## 1. Scientific Motivation

Automated clinical variant-interpretation pipelines routinely treat evolutionary conservation scores, multiple sequence alignments (MSAs), and predicted 3D protein coordinates as infallible black boxes. Across real clinical genes, however, four recurring failure modes silently degrade Variant of Uncertain Significance (VUS) prioritization:

1. **Coordinate Misattribution (Chapter 1):** Overlapping-gene `GENEINFO` entries (e.g., `PTEN|KLLN`) and alternative-isoform-only `missense_variant` tags misassign non-coding or non-canonical variants onto MANE Select transcripts.
2. **Paralog Contamination (Chapter 6, Module S5):** Mixing human out-paralogs (e.g., `TP63`/`TP73` with `TP53`, `TPTE`/`TPTE2` with `PTEN`, `BARD1` with `BRCA1`) into an ortholog MSA distorts site-wise Shannon entropy.
3. **Phylogenetic Long-Branch Attraction & Over-Trimming (Chapter 7, Module S5):** Rooting multi-domain trees with an ultra-distant, saturated outgroup (`Drosophila melanogaster` `p53`, `Q9N6D8`) under uniform-rate models or applying aggressive gap trimming (`>=95%` occupancy) discards parsimony-informative sites and introduces branch-length distortion or discordant `UFBoot` / `SH-aLRT` node support.
4. **Unfiltered AlphaFold IDR Contacts & Apo-Monomer Blind Spots (Chapter 7, Module S2):** Computing naive `Cβ` contact coordination across full AlphaFold DB v6 monomers treats flexible intrinsically disordered regions (`pLDDT < 50`, e.g., ~80% of `BRCA1`) as folded cores while omitting essential non-protein cofactors (`Zn²⁺`, `Mg²⁺`, `ADP`), nucleic acids (`DNA`), catalytic ligands (`TLA`), and oligomeric partners (`BARD1`, `BACH1`, `GluN1`, `MSH6`). Transmembrane ion-channel subunits (`GRIN2B`) additionally violate globular aqueous burial assumptions because pore-lining and lipid-facing helices exhibit fewer intramolecular `Cβ` contacts.

---

## 2. Five-Gene Multi-Archetype Clinical Panel

| Gene | UniProt | MANE Select Transcript | Length (aa) | Structural Archetype | Disease Domain | Experimental wwPDB Complex(es) | Out-Paralogs Tested |
| :--- | :--- | :--- | ---: | :--- | :--- | :--- | :--- |
| **`TP53`** | `P04637` | `NM_000546.6` / `ENST00000269305` | 393 | DNA-binding `Zn²⁺` tetrameric TF | Oncology (Li-Fraumeni / somatic) | `1TUP` (DBD + DNA + `ZN`) | `TP63`, `TP73` |
| **`PTEN`** | `P60484` | `NM_000314.8` / `ENST00000371953` | 403 | Phosphatase (`P-loop` active site) | Oncology / Cowden syndrome | `1D5R` (phosphatase/C2 + `TLA` + `P-loop`) | `TPTE`, `TPTE2` |
| **`BRCA1`** | `P38398` | `NM_007294.4` / `ENST00000357654` | 1,863 | `IDR`-rich scaffold (`RING`/`BRCT`) | Hereditary breast/ovarian cancer | `1JM7` (`RING`–`BARD1` + `ZN`), `1T29` (`BRCT` + `BACH1`) | `BARD1` |
| **`GRIN2B`** | `Q13224` | `NM_000834.5` / `ENST00000609686` | 1,484 | Transmembrane NMDA ion channel | Neurogenetics (epilepsy / NDD) | `7EU8` (Cryo-EM `GluN1`–`GluN2B` heterotetramer) | `GRIN2A`, `GRIN2C`, `GRIN2D` |
| **`MSH2`** | `P43246` | `NM_000251.3` / `ENST00000233146` | 934 | `ATPase` mismatch-repair clamp | Lynch syndrome / MMR | `2O8B` (`MutSα` + DNA + `ADP`/`MG`) | `MSH6`, `MSH3` |

---

## 3. Falsifiable Hypotheses (Claim–Baseline–Falsification Triplets)

| ID | Exact Claim | Explicit Baseline & Scope | Falsification Criterion |
| :--- | :--- | :--- | :--- |
| **`H1`** | Mixing human out-paralogs into vertebrate ortholog MSAs systematically inflates residue-wise Shannon entropy (`ΔH > 0`) across the 5-gene panel and degrades or distorts conservation rankings relative to ortholog-clean MSAs. | Ortholog-clean `MAFFT L-INS-i` MSA per gene (`13–16` vertebrate species) with identical human residue indexing. | Reject if mean `ΔH <= 0` in the majority of genes or if `M3_Clean_Phylo` fails to match/exceed `M2_Paralog_MSA` in pooled LOGO `AUROC`. |
| **`H2`** | On the multi-domain `TP53/TP63/TP73` family, replacing a proximal chordate outgroup (`Ciona intestinalis`, `Q4H2Z8`) with an ultra-distant outgroup (`Drosophila melanogaster` `p53`, `Q9N6D8`) inflates outgroup branch length (saturation/LBA risk), and aggressive `>=95%` occupancy trimming destroys parsimony-informative (`PI`) sites and degrades dual node support (`SH-aLRT ≥ 80%` & `UFBoot ≥ 95%`). | Reference `IQ-TREE v2.4.0` tree: proximal outgroup + ClipKIT-style `smart-gap` trimming + BIC-selected `-m MFP` with `-B 1000 -alrt 1000 -bnni`. | Reject if distant outgroup branch length is not inflated relative to ingroup tips or if aggressive trimming retains `>=95%` of `PI` sites without loss of support. |
| **`H3`** | Unfiltered AlphaFold DB v6 monomer `Cβ` contact counts create hallucinated structural contacts inside disordered regions (`pLDDT < 50`), while experimental `wwPDB` holo-complex proximity (`d_func_3d <= 6.0 Å`) significantly enriches `ClinVar P/LP` over `B/LB` variants. Transmembrane `GRIN2B` `P/LP` variants exhibit lower naive aqueous `Cβ` contacts than globular `P/LP` variants. | Unfiltered monomer `Cβ` contact count (`8.0 Å`, `|i - j| >= 3`) on `AlphaFold DB v6` coordinates; non-pocket resolved residues (`d_func_3d > 6.0 Å`). | Reject if zero benign variants in `IDRs` receive `Cβ >= 4`, or if Fisher exact `OR <= 1.5` (`p >= 0.05`) for `≤6 Å` holo-shell enrichment. |
| **`H4`** | Under strict Leave-One-Gene-Out (`K = 5` folds) L2-regularized logistic regression with zero fold leakage, integrating ortholog-clean evolutionary metrics with `pLDDT`/`PAE`-gated and holo-`wwPDB` 3D features (`M5_Gated_Phylo_Holo3D`) outperforms biochemical-only (`M1`), paralog-mixed (`M2`), clean-phylogeny-only (`M3`), and naive-3D (`M4`) baselines, and remains stable under sensitivity perturbations (`≥2★` ClinVar subset, `pLDDT >= 70` structured subset, drop-`PTEN`, drop-`BRCA1`). | Out-of-fold pooled `AUROC`, `AUPRC`, and `Brier score` across unambiguous `ClinVar` missense SNVs; external reference `AlphaMissense v6`. | Reject if `M5` loses to `M3` on `≥2★` ClinVar variants or collapses below `AUROC = 0.80` when dropping `PTEN` or `BRCA1`. |

---

## 4. Feature Causal DAG & Anti-Leakage Architecture

- **Exposure / Target:** Binary clinical pathogenicity label (`ClinVar` `Pathogenic`/`Likely_pathogenic` = `1` vs. `Benign`/`Likely_benign` = `0`). `VUS` and `Conflicting` variants are **strictly excluded** from model training and validation.
- **No Target Leakage:** Median imputation (`SimpleImputer`) and standardization (`StandardScaler`) are fit **exclusively** inside each 4-gene training fold before scoring the held-out 5th gene.
- **White-Box Separation from External Deep Learning:** `AlphaMissense v6` (`M6_AlphaMissense_Ref`) is evaluated solely as an external reference benchmark and is **never** passed as an input feature to `M1–M5`.
- **Anti-Double-Counting ACMG Rule:** In Tavtigian Bayesian VUS tiering, `PM1 (+2)` captures *local experimental 3D holo proximity* (`d_func_3d <= 6.0 Å` with `pLDDT >= 70`), while `PP3/BP4` is calibrated from the out-of-fold `M5` score. `PM2_Supporting (+1)` is intentionally **omitted** because external `gnomAD v4.1` population allele-frequency verification is outside this offline workflow.

---

## 5. Explicit Untested Space & Limitations

1. **Population Frequency (`gnomAD v4.1`):** Absence in population cohorts (`PM2_Supporting`) and common benign cutoffs (`BA1`/`BS1`) are not queried in this repository and must be verified before clinical reporting.
2. **Splicing & Regulatory Effects:** Coding missense models cannot detect cryptic splice-site activation (e.g., `SpliceAI`), promoter/UTR loss, or exon-skipping effects.
3. **Thermodynamic `ΔΔG` & Conformational Dynamics:** Rigid-body crystal/Cryo-EM snapshots do not capture protein-folding free-energy changes (`FoldX`/`Rosetta ΔΔG`), allosteric transitions, or post-translational modifications (phosphorylation/ubiquitination).
4. **Small Panel Size (`K = 5` Genes):** While span-diverse across oncology, neurogenetics, and membrane/scaffold archetypes, 5 genes cannot guarantee calibration across every human protein family (e.g., GPCRs, collagens, antibodies).
5. **ClinVar Ascertainment Bias:** Unambiguous `P/LP` and `B/LB` counts reflect clinical submission bias (most starkly in `PTEN`: `273 P/LP` vs. `10 B/LB` canonical SNVs).
