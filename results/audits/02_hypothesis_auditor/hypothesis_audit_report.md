# Layer 1 & Layer 2 Scientific Hypothesis Audit Report (v3.0)

- **Layer 1 Brute-Force Shannon Entropy Spot-Check:** `PASS` (5/5 sentinel sites exact match)
- **Holo ≤6 Å Functional Shell Enrichment (CMH Stratified by Gene):** `OR = 2.202` (95% CI `1.576–3.077`, `p = 4.11e-06`, Breslow–Day homogeneity `p = 0.0964`)
- **Unstratified Pooled Reference (for Confounding Comparison):** `OR = 2.406` (`p = 1.37e-09`)
- **Residue-Collapsed CMH Sensitivity:** `OR = 1.926` (`p = 2.46e-03`)
- **Hallucinated IDR Contacts (`pLDDT < 50`, `Cβ ≥ 4`):** `65` residues (`13` benign ClinVar variants)

## Counterfactual Perturbation Matrix

| ID | Hypothesis Tested | n | Primary | Baseline | Delta | Verdict |
|---|---|---:|---:|---:|---:|---|
| `P1_ReviewStars_ge2` | H4: Integrated M5 >= Clean Phylo M3 | 1,104 | 0.9493 | 0.8936 | +0.0557 | **PASS** |
| `P2_Confident_pLDDT_ge70` | H3/H4: Gated Holo-3D M5 >= Naive AF3D M4 | 1,485 | 0.875 | 0.8015 | +0.0735 | **PASS** |
| `P3_Holo_Shell_6A_CMH_Enrichment` | H3: Gene-stratified CMH OR > 1.5 (p < 0.05) | 1,463 | 2.202 | 1.0 | +1.2020 | **PASS** |
| `P4_Drop_PTEN_Imbalanced` | H4: M5 retains strong AUROC (>=0.80) without PTEN | 1,864 | 0.9336 | 0.9176 | +0.0159 | **PASS** |
| `P5_Drop_BRCA1_IDR_Heavy` | H4: M5 retains strong AUROC (>=0.80) without BRCA1 | 1,450 | 0.8868 | 0.9176 | -0.0308 | **PASS** |
| `P6a_Paralog_Entropy_Inflation` | H1: Paralog mixing inflates entropy in all 5 genes | 5,077 | 5.0 | 5.0 | +0.2401 | **PASS** |
| `P6b_Paralog_LOGO_AUROC_Contrast` | H1: Clean Phylo M3 >= Paralog-Mixed M2 in LOGO AUROC | 2,147 | 0.8371 | 0.9177 | -0.0806 | **FRAGILE** |
| `P7_External_Validation_VHL_MLH1` | External: Frozen 5-gene M5 AUROC >= 0.80 on untouched cohort | 448 | 0.8899 | 0.8345 | +0.0554 | **PASS** |

## Hypothesis Verdicts

- **H1 (Paralog Contamination Trap):** `FRAGILE`
- **H3 (AlphaFold IDR Hallucination & Holo-Complex Trap):** `ROBUST`
- **H4 (LOGO Integrated Gated Phylo + Holo-3D Model):** `ROBUST`
