# Layer 1 & Layer 2 Scientific Hypothesis Audit Report

- **Layer 1 Brute-Force Shannon Entropy Spot-Check:** `PASS` (5/5 sentinel sites exact match)
- **Holo ≤6 Å Functional Shell Enrichment (Fisher Exact):** `OR = 3.119`, `p = 5.83e-16` (`P/LP 350/1018` vs `B/LB 64/445`)
- **Hallucinated IDR Contacts (`pLDDT < 50`, `Cβ ≥ 4`):** `65` residues (`13` benign ClinVar variants)

## Counterfactual Perturbation Matrix

| ID | Hypothesis Tested | n | Primary | Baseline | Delta | Verdict |
|---|---|---:|---:|---:|---:|---|
| `P1_ReviewStars_ge2` | H4: Integrated M5 >= Clean Phylo M3 | 1,104 | 0.9617 | 0.9182 | +0.0435 | **PASS** |
| `P2_Confident_pLDDT_ge70` | H3/H4: Gated Holo-3D M5 >= Naive AF3D M4 | 1,485 | 0.8999 | 0.863 | +0.0369 | **PASS** |
| `P3_Holo_Shell_6A_Enrichment` | H3: P/LP enriched <=6 A from holo target | 1,463 | 3.119 | 1.0 | +2.1190 | **PASS** |
| `P4_Drop_PTEN_Imbalanced` | H4: M5 retains strong AUROC (>0.80) without PTEN | 1,864 | 0.9351 | 0.9377 | -0.0026 | **PASS** |
| `P5_Drop_BRCA1_IDR_Heavy` | H4: M5 retains strong AUROC (>0.80) without BRCA1 | 1,450 | 0.9127 | 0.9377 | -0.0250 | **PASS** |
| `P6_Paralog_Entropy_Inflation` | H1: Paralog mixing inflates entropy across panel | 5,077 | 5.0 | 5.0 | -0.0451 | **PASS** |

## Hypothesis Verdicts

- **H1 (Paralog Contamination Trap):** `FRAGILE`
- **H3 (AlphaFold IDR Hallucination & Holo-Complex Trap):** `ROBUST`
- **H4 (LOGO Integrated Gated Phylo + Holo-3D Model):** `ROBUST`
