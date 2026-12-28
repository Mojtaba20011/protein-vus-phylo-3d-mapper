#!/usr/bin/env python3
"""
Stage 04: Strict Leave-One-Gene-Out (LOGO) Benchmark & Bayesian ACMG VUS Triage (H4).

Benchmarks 6 models on unambiguous ClinVar missense variants across all 5 genes:
  - M1_Biochem             : BLOSUM62 + Grantham distance
  - M2_Paralog_MSA         : Biochem + paralog-contaminated Shannon entropy
  - M3_Clean_Phylo         : Biochem + ortholog-clean Shannon entropy + IQ-TREE2 ML site rate + gap fraction
  - M4_Naive_AF3D          : Clean_Phylo + ungated naive AlphaFold C-beta contacts
  - M5_Gated_Phylo_Holo3D  : Clean_Phylo + pLDDT/PAE-gated C-beta contacts + pLDDT + holo wwPDB log1p(d_func_3d) + TM/domain flags
  - M6_AlphaMissense_Ref   : External deep-learning AlphaMissense v6 reference score

All preprocessing (median imputation, StandardScaler) and L2-regularized LogisticRegression
fitting occur strictly inside each 4-gene LOGO training fold (zero data leakage).

Outputs:
  - data/processed/clinvar_5gene_annotated.csv
  - results/tables/logo_model_benchmark.csv
  - results/tables/logo_pairwise_tests.csv
  - results/tables/per_gene_logo_performance.csv
  - results/tables/clinvar_vus_prioritized_full.csv
  - results/tables/top_actionable_vus_candidates.csv
  - results/tables/pipeline_summary_metrics.json
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"

SEED = 42
N_BOOT = 2000

# Standard Grantham (1974) physico-chemical distance matrix (symmetric)
AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
_GRANTHAM_ROWS = {
    "A": [0, 112, 111, 126, 195, 91, 107, 60, 86, 94, 96, 106, 84, 113, 27, 99, 58, 148, 112, 64],
    "R": [112, 0, 86, 96, 180, 43, 54, 125, 29, 97, 102, 26, 91, 97, 103, 110, 71, 101, 77, 96],
    "N": [111, 86, 0, 23, 139, 46, 42, 80, 68, 149, 153, 94, 142, 158, 91, 46, 65, 174, 143, 133],
    "D": [126, 96, 23, 0, 154, 61, 45, 94, 81, 168, 172, 101, 160, 177, 108, 65, 85, 181, 160, 152],
    "C": [195, 180, 139, 154, 0, 154, 170, 159, 174, 198, 198, 202, 196, 205, 169, 112, 149, 215, 194, 192],
    "Q": [91, 43, 46, 61, 154, 0, 29, 87, 24, 109, 113, 53, 101, 116, 76, 68, 42, 130, 99, 96],
    "E": [107, 54, 42, 45, 170, 29, 0, 98, 40, 134, 138, 56, 126, 140, 93, 80, 65, 152, 122, 121],
    "G": [60, 125, 80, 94, 159, 87, 98, 0, 98, 135, 138, 127, 127, 153, 42, 56, 59, 184, 147, 109],
    "H": [86, 29, 68, 81, 174, 24, 40, 98, 0, 94, 99, 32, 87, 100, 77, 89, 47, 115, 83, 84],
    "I": [94, 97, 149, 168, 198, 109, 134, 135, 94, 0, 5, 102, 10, 21, 95, 142, 89, 61, 33, 29],
    "L": [96, 102, 153, 172, 198, 113, 138, 138, 99, 5, 0, 107, 15, 22, 98, 145, 92, 61, 36, 32],
    "K": [106, 26, 94, 101, 202, 53, 56, 127, 32, 102, 107, 0, 95, 102, 103, 121, 78, 110, 85, 97],
    "M": [84, 91, 142, 160, 196, 101, 126, 127, 87, 10, 15, 95, 0, 28, 87, 135, 81, 67, 36, 21],
    "F": [113, 97, 158, 177, 205, 116, 140, 153, 100, 21, 22, 102, 28, 0, 114, 155, 103, 40, 22, 50],
    "P": [27, 103, 91, 108, 169, 76, 93, 42, 77, 95, 98, 103, 87, 114, 0, 74, 38, 147, 110, 68],
    "S": [99, 110, 46, 65, 112, 68, 80, 56, 89, 142, 145, 121, 135, 155, 74, 0, 58, 177, 144, 124],
    "T": [58, 71, 65, 85, 149, 42, 65, 59, 47, 89, 92, 78, 81, 103, 38, 58, 0, 128, 92, 69],
    "W": [148, 101, 174, 181, 215, 130, 152, 184, 115, 61, 61, 110, 67, 40, 147, 177, 128, 0, 37, 88],
    "Y": [112, 77, 143, 160, 194, 99, 122, 147, 83, 33, 36, 85, 36, 22, 110, 144, 92, 37, 0, 55],
    "V": [64, 96, 133, 152, 192, 96, 121, 109, 84, 29, 32, 97, 21, 50, 68, 124, 69, 88, 55, 0],
}

# Standard NCBI BLOSUM62 substitution matrix
_BLOSUM62_ROWS = {
    "A": [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    "R": [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    "N": [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    "D": [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    "C": [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    "Q": [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    "E": [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    "G": [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    "H": [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    "I": [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    "L": [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    "K": [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    "M": [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    "F": [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    "P": [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    "S": [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    "T": [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    "W": [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    "Y": [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    "V": [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
}

AA_IDX = {aa: i for i, aa in enumerate(AA_ORDER)}


def grantham(a: str, b: str) -> float:
    if a in _GRANTHAM_ROWS and b in AA_IDX:
        return float(_GRANTHAM_ROWS[a][AA_IDX[b]])
    return float("nan")


def blosum62(a: str, b: str) -> float:
    if a in _BLOSUM62_ROWS and b in AA_IDX:
        return float(_BLOSUM62_ROWS[a][AA_IDX[b]])
    return float("nan")


def bootstrap_auc_ci(y_true: np.ndarray, y_score: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED) -> Tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    n = len(y_true)
    base = float(roc_auc_score(y_true, y_score))
    vals = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt = y_true[idx]
        if len(np.unique(yt)) < 2:
            continue
        vals.append(roc_auc_score(yt, y_score[idx]))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return base, float(lo), float(hi)


def paired_bootstrap_delta_auc(
    y_true: np.ndarray, s_a: np.ndarray, s_b: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED
) -> Tuple[float, float, float, float]:
    """Returns (delta = AUC_A - AUC_B, ci_lo, ci_hi, two_sided_p_with_floor)."""
    rng = np.random.default_rng(seed)
    n = len(y_true)
    delta_obs = float(roc_auc_score(y_true, s_a) - roc_auc_score(y_true, s_b))
    deltas = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt = y_true[idx]
        if len(np.unique(yt)) < 2:
            continue
        deltas.append(roc_auc_score(yt, s_a[idx]) - roc_auc_score(yt, s_b[idx]))
    arr = np.array(deltas)
    lo, hi = np.percentile(arr, [2.5, 97.5])
    p_pos = (np.sum(arr <= 0) + 1) / (len(arr) + 1)
    p_neg = (np.sum(arr >= 0) + 1) / (len(arr) + 1)
    p_two = float(min(1.0, 2.0 * min(p_pos, p_neg)))
    return delta_obs, float(lo), float(hi), p_two


def tavtigian_posterior(points: float, prior: float = 0.10, o_pvst: float = 350.0) -> float:
    """Tavtigian et al. (2018, 2020) Bayesian ACMG posterior probability from point sum."""
    # PVS=+8, PS=+4, PM=+2, PP=+1 -> exponent = points / 8.0
    odds = o_pvst ** (points / 8.0)
    return float((odds * prior) / ((1.0 - prior) + odds * prior))


def assign_acmg_points_and_tier(row: pd.Series) -> Tuple[int, str, int, str, int, float, str]:
    """
    Transparent, non-circular ACMG evidence point calculation (without assuming unverified gnomAD PM2):
      - PM1 (+2): high-confidence pLDDT>=70 AND experimental wwPDB holo distance d_func_3d <= 6.0 A
      - PP3/BP4 from white-box out-of-fold LOGO M5 score:
          >= 0.85 -> PP3_Moderate (+2)
          >= 0.65 -> PP3_Supporting (+1)
          <= 0.15 -> BP4_Moderate (-2)
          <= 0.30 -> BP4_Supporting (-1)
          else    -> Indeterminate (0)
      Note: PM2_Supporting (+1) is intentionally excluded until external gnomAD v4.1 absence is verified.
    """
    plddt = float(row["plddt"]) if pd.notna(row["plddt"]) else 0.0
    d_func = float(row["d_func_3d_A"]) if pd.notna(row["d_func_3d_A"]) else 999.0
    p_m5 = float(row["pred_M5_Gated_Phylo_Holo3D"])

    if plddt >= 70.0 and d_func <= 6.0:
        pm1_pts, pm1_lbl = 2, "PM1(+2)"
    else:
        pm1_pts, pm1_lbl = 0, "None"

    if p_m5 >= 0.85:
        comp_pts, comp_lbl = 2, "PP3_Mod(+2)"
    elif p_m5 >= 0.65:
        comp_pts, comp_lbl = 1, "PP3_Sup(+1)"
    elif p_m5 <= 0.15:
        comp_pts, comp_lbl = -2, "BP4_Mod(-2)"
    elif p_m5 <= 0.30:
        comp_pts, comp_lbl = -1, "BP4_Sup(-1)"
    else:
        comp_pts, comp_lbl = 0, "Indet(0)"

    total_pts = pm1_pts + comp_pts
    post_p = tavtigian_posterior(float(total_pts))

    if total_pts >= 4:
        tier = "Tier1_HighPriority_Assay"
    elif total_pts >= 2:
        tier = "Tier2_Moderate_Suspicion"
    elif total_pts <= -2:
        tier = "Tier4_BenignLeaning"
    else:
        tier = "Tier3_Indeterminate_VUS"
    return pm1_pts, pm1_lbl, comp_pts, comp_lbl, total_pts, round(post_p, 4), tier


def make_logreg_pipeline() -> Pipeline:
    return Pipeline([
        ("imp", SimpleImputer(strategy="median")),
        ("sc", StandardScaler()),
        ("clf", LogisticRegression(C=1.0, max_iter=2000, random_state=SEED, class_weight="balanced")),
    ])


def main() -> int:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    clin = pd.read_csv(PROC_DIR / "clinvar_5gene_missense_canonical.csv")
    phylo = pd.read_csv(PROC_DIR / "per_residue_phylo_features.csv")
    s3d = pd.read_csv(PROC_DIR / "per_residue_3d_features.csv")

    # Merge evolutionary & 3D structural tables on (gene, aa_pos)
    df = clin.merge(
        phylo[["gene", "aa_pos", "gap_frac", "shannon_entropy", "conservation_norm", "js_divergence", "ml_rate", "shannon_entropy_paralog", "gap_frac_paralog", "conservation_paralog", "delta_entropy_paralog"]],
        on=["gene", "aa_pos"],
        how="left",
    ).merge(
        s3d[["gene", "aa_pos", "plddt", "is_idr_plddt_lt50", "is_confident_plddt_ge70", "is_tm_or_pore", "is_uniprot_domain", "n_cb_naive_8A", "n_cb_gated_8A", "idr_min_dist_to_folded_A", "d_func_3d_A", "d_func_source_pdb", "in_wwpdb_resolved"]],
        on=["gene", "aa_pos"],
        how="left",
    )

    df["blosum62"] = [blosum62(a, b) for a, b in zip(df["ref_aa"], df["alt_aa"])]
    df["grantham"] = [grantham(a, b) for a, b in zip(df["ref_aa"], df["alt_aa"])]
    df["log1p_d_func_3d"] = np.log1p(df["d_func_3d_A"].fillna(35.0))
    df["in_wwpdb_num"] = df["in_wwpdb_resolved"].fillna(False).astype(float)
    df["is_tm_num"] = df["is_tm_or_pore"].fillna(False).astype(float)
    df["is_dom_num"] = df["is_uniprot_domain"].fillna(False).astype(float)
    df["log1p_ml_rate"] = np.log1p(df["ml_rate"].clip(lower=0.0))

    feature_sets: Dict[str, List[str]] = {
        "M1_Biochem": ["blosum62", "grantham"],
        "M2_Paralog_MSA": ["blosum62", "grantham", "shannon_entropy_paralog", "gap_frac_paralog"],
        "M3_Clean_Phylo": ["blosum62", "grantham", "shannon_entropy", "gap_frac", "log1p_ml_rate"],
        "M4_Naive_AF3D": ["blosum62", "grantham", "shannon_entropy", "gap_frac", "log1p_ml_rate", "n_cb_naive_8A"],
        "M5_Gated_Phylo_Holo3D": [
            "blosum62", "grantham", "shannon_entropy", "gap_frac", "log1p_ml_rate",
            "n_cb_gated_8A", "plddt", "log1p_d_func_3d", "in_wwpdb_num", "is_tm_num", "is_dom_num",
        ],
    }

    # Unambiguous labeled benchmark: Pathogenic_LP (1) vs Benign_LB (0)
    bench_mask = df["clnsig_category"].isin(["Pathogenic_LP", "Benign_LB"])
    bench = df[bench_mask].copy().reset_index(drop=True)
    y = (bench["clnsig_category"] == "Pathogenic_LP").astype(int).values
    genes_arr = bench["gene"].values
    unique_genes = sorted(df["gene"].unique())

    print(f"[Stage 04] Benchmark variants: n={len(bench)} (P/LP={int(y.sum())}, B/LB={int((1-y).sum())}) across {len(unique_genes)} genes.", flush=True)

    # Strict Leave-One-Gene-Out (LOGO) out-of-fold predictions
    oof_preds: Dict[str, np.ndarray] = {}
    for mname, cols in feature_sets.items():
        oof = np.zeros(len(bench), dtype=np.float64)
        for held_gene in unique_genes:
            tr_idx = genes_arr != held_gene
            te_idx = genes_arr == held_gene
            pipe = make_logreg_pipeline()
            pipe.fit(bench.loc[tr_idx, cols], y[tr_idx])
            oof[te_idx] = pipe.predict_proba(bench.loc[te_idx, cols])[:, 1]
        oof_preds[mname] = oof
        bench[f"pred_{mname}"] = oof

    # External reference AlphaMissense v6 (available subset)
    am_valid_mask = bench["am_pathogenicity"].notna().values
    oof_preds["M6_AlphaMissense_Ref"] = bench["am_pathogenicity"].values

    # Fit full 5-gene M5 model strictly for scoring unlabeled VUS/Conflicting variants (no target leakage from VUS)
    full_m5 = make_logreg_pipeline()
    full_m5.fit(bench[feature_sets["M5_Gated_Phylo_Holo3D"]], y)
    df["pred_M5_Gated_Phylo_Holo3D"] = full_m5.predict_proba(df[feature_sets["M5_Gated_Phylo_Holo3D"]])[:, 1]
    # Replace labeled benchmark rows with strict OOF predictions for zero-optimism reporting
    bench_pred_map = dict(zip(zip(bench["gene"], bench["pos_grch38"], bench["ref"], bench["alt"]), bench["pred_M5_Gated_Phylo_Holo3D"]))
    df["pred_M5_Gated_Phylo_Holo3D"] = [
        bench_pred_map.get((g, p, r, a), pv)
        for g, p, r, a, pv in zip(df["gene"], df["pos_grch38"], df["ref"], df["alt"], df["pred_M5_Gated_Phylo_Holo3D"])
    ]

    # Benchmark summary table (all 6 models)
    bm_rows = []
    for mname in list(feature_sets.keys()) + ["M6_AlphaMissense_Ref"]:
        scores = oof_preds[mname]
        if mname == "M6_AlphaMissense_Ref":
            yt = y[am_valid_mask]
            sc = scores[am_valid_mask]
        else:
            yt = y
            sc = scores
        auc, lo, hi = bootstrap_auc_ci(yt, sc)
        ap = float(average_precision_score(yt, sc))
        brier = float(brier_score_loss(yt, sc))
        bm_rows.append({
            "model": mname,
            "n_eval": int(len(yt)),
            "n_plp": int(yt.sum()),
            "n_blb": int((1 - yt).sum()),
            "auroc": round(auc, 4),
            "auroc_ci_lo": round(lo, 4),
            "auroc_ci_hi": round(hi, 4),
            "auprc": round(ap, 4),
            "brier_score": round(brier, 4),
        })
        print(f"  [LOGO] {mname:24s} AUROC={auc:.4f} (95% CI {lo:.4f}-{hi:.4f}) | AUPRC={ap:.4f} | Brier={brier:.4f}", flush=True)

    bm_df = pd.DataFrame(bm_rows)
    bm_df.to_csv(TABLES_DIR / "logo_model_benchmark.csv", index=False)

    # Pairwise paired bootstrap comparisons
    pairs = [
        ("M3_Clean_Phylo", "M2_Paralog_MSA", "H1: Paralog removal gain"),
        ("M5_Gated_Phylo_Holo3D", "M3_Clean_Phylo", "H3/H4: Adding gated Holo-3D to clean phylo"),
        ("M5_Gated_Phylo_Holo3D", "M4_Naive_AF3D", "H3: Gating + wwPDB Holo vs naive AF C-beta"),
        ("M6_AlphaMissense_Ref", "M5_Gated_Phylo_Holo3D", "External DL vs white-box M5"),
    ]
    pw_rows = []
    for a, b, desc in pairs:
        if "AlphaMissense" in a or "AlphaMissense" in b:
            yt = y[am_valid_mask]
            sa = oof_preds[a][am_valid_mask]
            sb = oof_preds[b][am_valid_mask]
        else:
            yt = y
            sa = oof_preds[a]
            sb = oof_preds[b]
        d_auc, ci_lo, ci_hi, p_val = paired_bootstrap_delta_auc(yt, sa, sb)
        pw_rows.append({
            "comparison": f"{a} vs {b}",
            "hypothesis": desc,
            "n_eval": int(len(yt)),
            "delta_auroc": round(d_auc, 4),
            "ci_lo": round(ci_lo, 4),
            "ci_hi": round(ci_hi, 4),
            "paired_bootstrap_p": round(p_val, 5),
            "p_floor_note": f"< {1/(N_BOOT+1):.4f}" if p_val <= 2.0 / (N_BOOT + 1) else "exact",
        })
    pw_df = pd.DataFrame(pw_rows)
    pw_df.to_csv(TABLES_DIR / "logo_pairwise_tests.csv", index=False)

    # Per-gene LOGO AUROC performance
    pg_rows = []
    for g in unique_genes:
        gm = (bench["gene"] == g).values
        yt = y[gm]
        row = {"gene": g, "n_plp": int(yt.sum()), "n_blb": int((1 - yt).sum()), "n_total": int(gm.sum())}
        for mname in list(feature_sets.keys()) + ["M6_AlphaMissense_Ref"]:
            sc = oof_preds[mname][gm]
            valid = ~np.isnan(sc)
            row[f"auroc_{mname}"] = round(float(roc_auc_score(yt[valid], sc[valid])), 4) if valid.sum() > 0 and len(np.unique(yt[valid])) == 2 else float("nan")
        pg_rows.append(row)
    pg_df = pd.DataFrame(pg_rows)
    pg_df.to_csv(TABLES_DIR / "per_gene_logo_performance.csv", index=False)

    # Bayesian ACMG / Tavtigian VUS Triage (all VUS variants)
    acmg_res = [assign_acmg_points_and_tier(r) for _, r in df.iterrows()]
    df["pm1_pts"] = [x[0] for x in acmg_res]
    df["pm1_code"] = [x[1] for x in acmg_res]
    df["comp_pts"] = [x[2] for x in acmg_res]
    df["comp_code"] = [x[3] for x in acmg_res]
    df["tavtigian_pts_no_pm2"] = [x[4] for x in acmg_res]
    df["tavtigian_post_p_no_pm2"] = [x[5] for x in acmg_res]
    df["vus_priority_tier"] = [x[6] for x in acmg_res]

    df.to_csv(PROC_DIR / "clinvar_5gene_annotated.csv", index=False)

    vus_df = df[df["clnsig_category"] == "VUS"].copy()
    vus_df = vus_df.sort_values(["tavtigian_pts_no_pm2", "pred_M5_Gated_Phylo_Holo3D"], ascending=[False, False]).reset_index(drop=True)
    vus_df.to_csv(TABLES_DIR / "clinvar_vus_prioritized_full.csv", index=False)

    # Top 5 actionable high-priority VUS candidates per gene
    top_cands = []
    for g in unique_genes:
        sub = vus_df[vus_df["gene"] == g].head(5)
        top_cands.append(sub)
    top_df = pd.concat(top_cands, ignore_index=True)
    keep_cols = [
        "gene", "protein_variant", "pos_grch38", "ref", "alt", "review_stars",
        "shannon_entropy", "ml_rate", "plddt", "d_func_3d_A", "d_func_source_pdb",
        "pred_M5_Gated_Phylo_Holo3D", "am_pathogenicity", "am_class",
        "pm1_code", "comp_code", "tavtigian_pts_no_pm2", "tavtigian_post_p_no_pm2",
        "vus_priority_tier", "disease",
    ]
    top_df[keep_cols].to_csv(TABLES_DIR / "top_actionable_vus_candidates.csv", index=False)

    # Concordance between white-box M5 and black-box AlphaMissense on VUS
    vus_am = vus_df.dropna(subset=["am_pathogenicity"])
    rho_vus, p_vus = spearmanr(vus_am["pred_M5_Gated_Phylo_Holo3D"], vus_am["am_pathogenicity"])

    tier_counts = vus_df["vus_priority_tier"].value_counts().to_dict()
    tier_by_gene = pd.crosstab(vus_df["gene"], vus_df["vus_priority_tier"]).to_dict(orient="index")

    # Summary JSON for Stage 06 HTML report & Reviewer #2 reconciliation
    ch1_df = pd.read_csv(TABLES_DIR / "ch1_coordinate_forensics_summary.csv")
    par_df = pd.read_csv(TABLES_DIR / "paralog_conservation_audit.csv")
    lba_df = pd.read_csv(TABLES_DIR / "phylo_trimming_lba_audit.csv")
    sup_df = pd.read_csv(TABLES_DIR / "structural_superposition_summary.csv")
    trap_df = pd.read_csv(TABLES_DIR / "structural_traps_audit.csv")

    summary = {
        "n_genes": len(unique_genes),
        "genes": unique_genes,
        "total_canonical_missense": int(len(df)),
        "benchmark_n_total": int(len(bench)),
        "benchmark_n_plp": int(y.sum()),
        "benchmark_n_blb": int((1 - y).sum()),
        "n_vus_total": int(len(vus_df)),
        "n_conflicting_total": int((df["clnsig_category"] == "Conflicting").sum()),
        "logo_auroc_M1_Biochem": float(bm_df.loc[bm_df["model"] == "M1_Biochem", "auroc"].iloc[0]),
        "logo_auroc_M2_Paralog_MSA": float(bm_df.loc[bm_df["model"] == "M2_Paralog_MSA", "auroc"].iloc[0]),
        "logo_auroc_M3_Clean_Phylo": float(bm_df.loc[bm_df["model"] == "M3_Clean_Phylo", "auroc"].iloc[0]),
        "logo_auroc_M4_Naive_AF3D": float(bm_df.loc[bm_df["model"] == "M4_Naive_AF3D", "auroc"].iloc[0]),
        "logo_auroc_M5_Gated_Phylo_Holo3D": float(bm_df.loc[bm_df["model"] == "M5_Gated_Phylo_Holo3D", "auroc"].iloc[0]),
        "logo_auroc_M6_AlphaMissense_Ref": float(bm_df.loc[bm_df["model"] == "M6_AlphaMissense_Ref", "auroc"].iloc[0]),
        "vus_spearman_m5_vs_alphamissense": round(float(rho_vus), 4),
        "vus_spearman_p": float(p_vus),
        "vus_tier_counts": {k: int(v) for k, v in tier_counts.items()},
        "vus_tier_by_gene": tier_by_gene,
        "total_idr_false_contacts_res": int(trap_df["idr_res_with_naive_contacts_ge4"].sum()),
        "total_blb_idr_false_contacts": int(trap_df["blb_idr_false_contacts_ge4"].sum()),
        "mean_kabsch_rmsd_A": round(float(sup_df["kabsch_rmsd_A"].mean()), 3),
        "max_kabsch_rmsd_A": round(float(sup_df["kabsch_rmsd_A"].max()), 3),
        "min_kabsch_rmsd_A": round(float(sup_df["kabsch_rmsd_A"].min()), 3),
        "mean_paralog_delta_entropy": round(float(par_df["mean_delta_entropy"].mean()), 4),
        "total_af_hg38_concordance_pct": round(
            100.0 * ch1_df["af_hg38_exact_match"].sum() / max((ch1_df["af_hg38_exact_match"].sum() + ch1_df["af_hg38_discordant"].sum()), 1), 3
        ),
        "total_alt_isoform_pitfall": int(ch1_df["pitfall_alt_isoform_only_outside_mane_cds"].sum()),
        "total_overlap_gene_pitfall": int(ch1_df["pitfall_overlapping_gene_outside_mane_cds"].sum()),
        "n_phylo_designs": int(len(lba_df)),
    }
    (TABLES_DIR / "pipeline_summary_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== VUS PRIORITY TIER COUNTS ===")
    for k, v in sorted(tier_counts.items()):
        print(f"  {k}: {v} ({100*v/len(vus_df):.1f}%)")
    print(f"  M5 vs AlphaMissense Spearman rho on VUS: {rho_vus:.4f} (n={len(vus_am)})")
    print("\n[DONE] Stage 04 complete.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
