#!/usr/bin/env python3
"""
Stage 04: Strict Leave-One-Gene-Out (LOGO) Benchmark, Nested Calibration,
          3-Level Bootstrap CIs, Zero-Double-Counting Research Prioritization,
          and Untouched 2-Gene External Validation (VHL + MLH1).

Key v2.0 upgrades:
  - Zero double-counting: removes PM1(+2) stacking on top of M5.
  - Primary triage output is clearly labeled Research Priority (Research Use Only).
  - Exploratory Tavtigian points come strictly from M3_Clean_Phylo (0 structural features)
    using empirically validated LR+/LR- bands (Pejaver/ClinGen SVI inspired).
  - Nested out-of-fold Platt Scaling (Sigmoid) & Isotonic calibration inside each LOGO fold.
  - Reports Variant-level, Residue-cluster, and Gene-cluster (K=5) bootstrap 95% CIs
    plus unweighted Macro-Gene AUROC.
  - Scores every VUS in gene G using the LOGO fold model trained WITHOUT gene G
    (true out-of-fold scoring with zero residue overlap with training labels).
  - Evaluates the frozen 5-gene models on an independent 2-gene External Validation
    cohort (VHL + MLH1).
  - Emits results/tables/key_metrics.json as the Single Source of Truth.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy.special import logit
from scipy.stats import spearmanr
from sklearn.impute import SimpleImputer
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"

SEED = 42
N_BOOT = 2000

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

# Explicit feature partitioning (enforced disjointness for Zero Double-Counting)
STRUCTURAL_FEATURES = {
    "n_cb_naive_8A", "n_cb_gated_8A", "plddt", "log1p_d_func_3d",
    "in_wwpdb_num", "is_tm_num", "is_dom_num",
}

FEATURE_SETS: Dict[str, List[str]] = {
    "M1_Biochem": ["blosum62", "grantham"],
    "M2_Paralog_MSA": ["blosum62", "grantham", "shannon_entropy_paralog", "gap_frac_paralog"],
    "M3_Clean_Phylo": ["blosum62", "grantham", "shannon_entropy", "gap_frac", "log1p_ml_rate"],
    "M4_Naive_AF3D": ["blosum62", "grantham", "shannon_entropy", "gap_frac", "log1p_ml_rate", "n_cb_naive_8A"],
    "M5_Gated_Phylo_Holo3D": [
        "blosum62", "grantham", "shannon_entropy", "gap_frac", "log1p_ml_rate",
        "n_cb_gated_8A", "plddt", "log1p_d_func_3d", "in_wwpdb_num", "is_tm_num", "is_dom_num",
    ],
}

# Verify structural features never leak into M3_Clean_Phylo
assert set(FEATURE_SETS["M3_Clean_Phylo"]).isdisjoint(STRUCTURAL_FEATURES), "DOUBLE-COUNTING VIOLATION: M3 contains structural features!"


def grantham(a: str, b: str) -> float:
    if a in _GRANTHAM_ROWS and b in AA_IDX:
        return float(_GRANTHAM_ROWS[a][AA_IDX[b]])
    return float("nan")


def blosum62(a: str, b: str) -> float:
    if a in _BLOSUM62_ROWS and b in AA_IDX:
        return float(_BLOSUM62_ROWS[a][AA_IDX[b]])
    return float("nan")


def _make_lr(alpha_reg: float = 1.0, class_weight: str | None = "balanced") -> LogisticRegression:
    """Create LogisticRegression compatible with scikit-learn >= 1.10 without FutureWarning."""
    sig = inspect.signature(LogisticRegression.__init__)
    kwargs: Dict[str, Any] = {"max_iter": 2000, "random_state": SEED, "class_weight": class_weight}
    if "alpha" in sig.parameters:
        kwargs["alpha"] = alpha_reg
    else:
        kwargs["C"] = 1.0 / alpha_reg
    return LogisticRegression(**kwargs)


def make_logreg_pipeline(class_weight: str | None = "balanced") -> Pipeline:
    return Pipeline([
        ("imp", SimpleImputer(strategy="median")),
        ("sc", StandardScaler()),
        ("clf", _make_lr(alpha_reg=1.0, class_weight=class_weight)),
    ])


def _safe_logit(p: np.ndarray) -> np.ndarray:
    return logit(np.clip(p, 1e-5, 1.0 - 1e-5))


def fit_nested_calibrators(
    X_tr: pd.DataFrame,
    y_tr: np.ndarray,
    g_tr: np.ndarray,
    class_weight: str | None = "balanced",
) -> Tuple[Pipeline, LogisticRegression, IsotonicRegression]:
    """Fit base pipeline + Platt (sigmoid) & Isotonic calibrators on inner LOGO OOF predictions."""
    inner_genes = sorted(np.unique(g_tr))
    inner_oof = np.zeros(len(y_tr), dtype=np.float64)
    for ig in inner_genes:
        itr = g_tr != ig
        ite = g_tr == ig
        if len(np.unique(y_tr[itr])) < 2:
            inner_oof[ite] = 0.5
            continue
        p_in = make_logreg_pipeline(class_weight=class_weight)
        p_in.fit(X_tr.iloc[itr], y_tr[itr])
        inner_oof[ite] = p_in.predict_proba(X_tr.iloc[ite])[:, 1]

    base = make_logreg_pipeline(class_weight=class_weight)
    base.fit(X_tr, y_tr)

    platt = _make_lr(alpha_reg=1e-2, class_weight=None)
    platt.fit(_safe_logit(inner_oof).reshape(-1, 1), y_tr)

    iso = IsotonicRegression(y_min=0.001, y_max=0.999, out_of_bounds="clip")
    iso.fit(inner_oof, y_tr)
    return base, platt, iso


def apply_platt(platt: LogisticRegression, raw_probs: np.ndarray) -> np.ndarray:
    return platt.predict_proba(_safe_logit(raw_probs).reshape(-1, 1))[:, 1]


def compute_ece_quantile(y_true: np.ndarray, y_prob: np.ndarray, n_bins: int = 10) -> float:
    n_bins_eff = min(n_bins, max(2, len(y_true) // 10))
    edges = np.quantile(y_prob, np.linspace(0.0, 1.0, n_bins_eff + 1))
    edges = np.unique(edges)
    if len(edges) < 2:
        return float(abs(np.mean(y_true) - np.mean(y_prob)))
    total = len(y_true)
    ece = 0.0
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        if i == len(edges) - 2:
            m = (y_prob >= lo) & (y_prob <= hi)
        else:
            m = (y_prob >= lo) & (y_prob < hi)
        if np.any(m):
            ece += (m.sum() / total) * abs(float(np.mean(y_true[m])) - float(np.mean(y_prob[m])))
    return float(ece)


def calibration_slope_intercept(y_true: np.ndarray, y_prob: np.ndarray) -> Tuple[float, float]:
    if len(np.unique(y_true)) < 2:
        return float("nan"), float("nan")
    lr = _make_lr(alpha_reg=1e-4, class_weight=None)
    lr.fit(_safe_logit(y_prob).reshape(-1, 1), y_true)
    return float(lr.coef_[0][0]), float(lr.intercept_[0])


def bootstrap_auc_ci(
    y_true: np.ndarray, y_score: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED
) -> Tuple[float, float, float]:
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


def cluster_bootstrap_auc_ci(
    y_true: np.ndarray, y_score: np.ndarray, groups: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED
) -> Tuple[float, float]:
    rng = np.random.default_rng(seed)
    uniq = np.unique(groups)
    grp_indices = [np.where(groups == g)[0] for g in uniq]
    k = len(grp_indices)
    vals = []
    for _ in range(n_boot):
        picks = rng.integers(0, k, size=k)
        idx = np.concatenate([grp_indices[p] for p in picks])
        yt = y_true[idx]
        if len(np.unique(yt)) < 2:
            continue
        vals.append(roc_auc_score(yt, y_score[idx]))
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


def paired_bootstrap_delta_auc(
    y_true: np.ndarray, s_a: np.ndarray, s_b: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED
) -> Tuple[float, float, float, float]:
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


def compute_likelihood_ratio_table(y_true: np.ndarray, y_prob: np.ndarray, model_name: str) -> List[Dict[str, Any]]:
    bands = [
        ("ge_0.85", y_prob >= 0.85),
        ("0.65_to_0.85", (y_prob >= 0.65) & (y_prob < 0.85)),
        ("0.30_to_0.65", (y_prob > 0.30) & (y_prob < 0.65)),
        ("0.15_to_0.30", (y_prob > 0.15) & (y_prob <= 0.30)),
        ("le_0.15", y_prob <= 0.15),
    ]
    n_pos_tot = float(y_true.sum())
    n_neg_tot = float((1 - y_true).sum())
    rows: List[Dict[str, Any]] = []
    for lbl, mask in bands:
        n_pos = int(y_true[mask].sum())
        n_neg = int((1 - y_true[mask]).sum())
        tpr = n_pos / max(n_pos_tot, 1.0)
        fpr = n_neg / max(n_neg_tot, 1.0)
        lr = (tpr / fpr) if fpr > 0 else float("inf")
        # Pejaver/ClinGen SVI inspired point-band mapping (conservative)
        if lr >= 4.33:
            svi_tier = "PP3_Moderate_Band(+2)"
        elif lr >= 2.08:
            svi_tier = "PP3_Supporting_Band(+1)"
        elif lr <= 0.23:
            svi_tier = "BP4_Moderate_Band(-2)"
        elif lr <= 0.48:
            svi_tier = "BP4_Supporting_Band(-1)"
        else:
            svi_tier = "Indeterminate(0)"
        rows.append({
            "model": model_name,
            "score_band": lbl,
            "n_variants": int(mask.sum()),
            "n_plp": n_pos,
            "n_blb": n_neg,
            "obs_plp_frac": round(n_pos / max(int(mask.sum()), 1), 4),
            "empirical_lr": round(lr, 4) if np.isfinite(lr) else float("inf"),
            "svi_lr_band": svi_tier,
        })
    return rows


def build_structural_context(row: pd.Series) -> str:
    tags: List[str] = []
    plddt = float(row["plddt"]) if pd.notna(row["plddt"]) else 0.0
    d_direct = float(row["d_direct_func_A"]) if pd.notna(row["d_direct_func_A"]) else 999.0
    d_partner = float(row["d_partner_A"]) if pd.notna(row["d_partner_A"]) else 999.0
    ttype = str(row.get("d_func_target_type", ""))
    if d_direct <= 6.0:
        tags.append(f"DIRECT_HOLO_6A:{ttype or 'COFACTOR'}")
    elif d_partner <= 6.0:
        tags.append("PARTNER_INTERFACE_6A")
    if bool(row.get("is_uniprot_active_or_binding", False)):
        tags.append("UNIPROT_ACTIVE_BINDING")
    if bool(row.get("in_curated_functional_motif", False)):
        tags.append("CURATED_MOTIF")
    if plddt < 50.0:
        tags.append("IDR_PLDDT_LT50")
    elif not tags and plddt >= 70.0:
        tags.append("FOLDED_CORE")
    elif not tags:
        tags.append("LOW_CONF_LOOP")
    return ";".join(tags)


def assign_research_priority_no_double_count(
    row: pd.Series,
    m3_band_pts: Dict[str, int],
    blb_count_at_site: Dict[Tuple[str, int], int],
) -> Dict[str, Any]:
    """
    Transparent, ZERO-double-counting triage (Research Use Only — Non-Clinical):
      1) Primary Research Priority Tier uses calibrated OOF LOGO M5 score plus
         corroborating non-additive structural context (NO PM1 points stacked on M5!).
      2) Separate Exploratory Evo-Only score uses calibrated OOF LOGO M3_Clean_Phylo
         (0 structural features) mapped ONLY via empirically validated LR+/LR- bands.
    """
    p_m5 = float(row["pred_M5_oof_calibrated"])
    p_m3 = float(row["pred_M3_oof_calibrated"])
    plddt = float(row["plddt"]) if pd.notna(row["plddt"]) else 0.0
    d_direct = float(row["d_direct_func_A"]) if pd.notna(row["d_direct_func_A"]) else 999.0
    is_ab = bool(row.get("is_uniprot_active_or_binding", False))
    in_motif = bool(row.get("in_curated_functional_motif", False))

    direct_corroborated = (plddt >= 70.0) and ((d_direct <= 6.0) or is_ab or in_motif)
    if p_m5 >= 0.85 and direct_corroborated:
        tier = "Tier1_HighPriority_Assay"
    elif p_m5 >= 0.65:
        tier = "Tier2_Elevated_Molecular_Signal"
    elif p_m5 > 0.30:
        tier = "Tier3_Indeterminate_VUS"
    else:
        tier = "Tier4_Low_Molecular_Signal"

    # Exploratory NON-OVERLAPPING Evo-Only points (from M3_Clean_Phylo ONLY)
    if p_m3 >= 0.85:
        bkey = "ge_0.85"
    elif p_m3 >= 0.65:
        bkey = "0.65_to_0.85"
    elif p_m3 > 0.30:
        bkey = "0.30_to_0.65"
    elif p_m3 > 0.15:
        bkey = "0.15_to_0.30"
    else:
        bkey = "le_0.15"
    evo_pts = int(m3_band_pts.get(bkey, 0))
    evo_code_map = {2: "EVO_PP3_Mod(+2)", 1: "EVO_PP3_Sup(+1)", 0: "EVO_Indet(0)", -1: "EVO_BP4_Sup(-1)", -2: "EVO_BP4_Mod(-2)"}
    evo_code = evo_code_map.get(evo_pts, "EVO_Indet(0)")

    # Independent structural hotspot flag (strictly non-additive annotation)
    blb_here = blb_count_at_site.get((str(row["gene"]), int(row["aa_pos"])), 0)
    ind_struct_flag = (plddt >= 70.0) and (is_ab or d_direct <= 5.0) and (blb_here == 0)

    return {
        "research_priority_score": round(p_m5, 4),
        "research_priority_tier": tier,
        "structural_context_summary": build_structural_context(row),
        "exploratory_evo_only_pts": evo_pts,
        "exploratory_evo_only_code": evo_code,
        "independent_struct_hotspot_flag": bool(ind_struct_flag),
        "double_counting_audit": "NONE_STRUCT_EXCLUDED_FROM_EVO_SCORE",
    }


def _add_engineered_features(clin: pd.DataFrame, phylo: pd.DataFrame, s3d: pd.DataFrame, include_paralog: bool = True) -> pd.DataFrame:
    p_cols = ["gene", "aa_pos", "gap_frac", "shannon_entropy", "conservation_norm", "js_divergence", "ml_rate"]
    if include_paralog:
        p_cols += ["shannon_entropy_paralog", "gap_frac_paralog", "conservation_paralog", "delta_entropy_paralog"]
    s_cols = [
        "gene", "aa_pos", "plddt", "is_idr_plddt_lt50", "is_confident_plddt_ge70",
        "is_tm_or_pore", "is_uniprot_domain", "is_uniprot_active_or_binding", "in_curated_functional_motif",
        "n_cb_naive_8A", "n_cb_gated_8A", "idr_min_dist_to_folded_A",
        "d_dna_A", "d_ligand_A", "d_metal_A", "d_partner_A", "d_direct_func_A",
        "d_func_3d_A", "d_func_target_type", "d_func_source_pdb", "in_wwpdb_resolved",
    ]
    df = clin.merge(phylo[p_cols], on=["gene", "aa_pos"], how="left").merge(s3d[s_cols], on=["gene", "aa_pos"], how="left")
    df["blosum62"] = [blosum62(a, b) for a, b in zip(df["ref_aa"], df["alt_aa"])]
    df["grantham"] = [grantham(a, b) for a, b in zip(df["ref_aa"], df["alt_aa"])]
    df["log1p_d_func_3d"] = np.log1p(df["d_func_3d_A"].fillna(35.0))
    df["in_wwpdb_num"] = df["in_wwpdb_resolved"].fillna(False).astype(float)
    df["is_tm_num"] = df["is_tm_or_pore"].fillna(False).astype(float)
    df["is_dom_num"] = df["is_uniprot_domain"].fillna(False).astype(float)
    df["log1p_ml_rate"] = np.log1p(df["ml_rate"].clip(lower=0.0))
    return df


def main() -> int:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    clin = pd.read_csv(PROC_DIR / "clinvar_5gene_missense_canonical.csv")
    phylo = pd.read_csv(PROC_DIR / "per_residue_phylo_features.csv")
    s3d = pd.read_csv(PROC_DIR / "per_residue_3d_features.csv")
    df = _add_engineered_features(clin, phylo, s3d, include_paralog=True)

    # Sanity check: zero NaN ml_rate after Stage 02 fix
    n_nan_ml = int(df["ml_rate"].isna().sum())
    if n_nan_ml > 0:
        raise RuntimeError(f"CRITICAL: Found {n_nan_ml} NaN ml_rate values in Stage 04 input!")

    bench_mask = df["clnsig_category"].isin(["Pathogenic_LP", "Benign_LB"])
    bench = df[bench_mask].copy().reset_index(drop=True)
    y = (bench["clnsig_category"] == "Pathogenic_LP").astype(int).values
    genes_arr = bench["gene"].values
    res_groups = (bench["gene"].astype(str) + ":" + bench["aa_pos"].astype(str)).values
    unique_genes = sorted(df["gene"].unique())

    print(f"[Stage 04] Primary benchmark: n={len(bench)} (P/LP={int(y.sum())}, B/LB={int((1-y).sum())}) across {len(unique_genes)} genes.", flush=True)

    # Strict K=5 LOGO out-of-fold predictions + save fold models for true zero-overlap VUS scoring
    oof_preds: Dict[str, np.ndarray] = {}
    fold_models_m5_cal: Dict[str, Tuple[Pipeline, LogisticRegression]] = {}
    fold_models_m3_cal: Dict[str, Tuple[Pipeline, LogisticRegression]] = {}
    m5_oof_platt = np.zeros(len(bench), dtype=np.float64)
    m5_oof_iso = np.zeros(len(bench), dtype=np.float64)
    m3_oof_platt = np.zeros(len(bench), dtype=np.float64)

    for mname, cols in FEATURE_SETS.items():
        oof = np.zeros(len(bench), dtype=np.float64)
        for held_gene in unique_genes:
            tr_idx = genes_arr != held_gene
            te_idx = genes_arr == held_gene
            if mname == "M5_Gated_Phylo_Holo3D":
                base, platt, iso = fit_nested_calibrators(bench.loc[tr_idx, cols], y[tr_idx], genes_arr[tr_idx])
                raw_p = base.predict_proba(bench.loc[te_idx, cols])[:, 1]
                oof[te_idx] = raw_p
                m5_oof_platt[te_idx] = apply_platt(platt, raw_p)
                m5_oof_iso[te_idx] = iso.predict(raw_p)
                fold_models_m5_cal[held_gene] = (base, platt)
            elif mname == "M3_Clean_Phylo":
                base, platt, _ = fit_nested_calibrators(bench.loc[tr_idx, cols], y[tr_idx], genes_arr[tr_idx])
                raw_p = base.predict_proba(bench.loc[te_idx, cols])[:, 1]
                oof[te_idx] = raw_p
                m3_oof_platt[te_idx] = apply_platt(platt, raw_p)
                fold_models_m3_cal[held_gene] = (base, platt)
            else:
                pipe = make_logreg_pipeline()
                pipe.fit(bench.loc[tr_idx, cols], y[tr_idx])
                oof[te_idx] = pipe.predict_proba(bench.loc[te_idx, cols])[:, 1]
        oof_preds[mname] = oof
        bench[f"pred_{mname}"] = oof

    bench["pred_M5_oof_raw"] = oof_preds["M5_Gated_Phylo_Holo3D"]
    bench["pred_M5_oof_platt"] = m5_oof_platt
    bench["pred_M5_oof_iso"] = m5_oof_iso
    bench["pred_M3_oof_platt"] = m3_oof_platt

    am_valid_mask = bench["am_pathogenicity"].notna().values
    oof_preds["M6_AlphaMissense_Ref"] = bench["am_pathogenicity"].values

    # Choose calibrated M5 (Platt/Sigmoid for smoothness + out-of-gene stability)
    brier_raw = float(brier_score_loss(y, oof_preds["M5_Gated_Phylo_Holo3D"]))
    brier_platt = float(brier_score_loss(y, m5_oof_platt))
    brier_iso = float(brier_score_loss(y, m5_oof_iso))
    ece_raw = compute_ece_quantile(y, oof_preds["M5_Gated_Phylo_Holo3D"])
    ece_platt = compute_ece_quantile(y, m5_oof_platt)
    ece_iso = compute_ece_quantile(y, m5_oof_iso)
    print(
        f"  [Calibration M5] Raw Brier={brier_raw:.4f}/ECE={ece_raw:.4f} | "
        f"Platt Brier={brier_platt:.4f}/ECE={ece_platt:.4f} | Isotonic Brier={brier_iso:.4f}/ECE={ece_iso:.4f}",
        flush=True,
    )

    # Full Calibration Summary table (pooled + per-gene)
    cal_rows: List[Dict[str, Any]] = []
    cal_variants = [
        ("M5_Raw_Balanced", oof_preds["M5_Gated_Phylo_Holo3D"]),
        ("M5_Nested_Platt", m5_oof_platt),
        ("M5_Nested_Isotonic", m5_oof_iso),
        ("M3_Clean_Phylo_Platt", m3_oof_platt),
    ]
    for vname, probs in cal_variants:
        sl, ic = calibration_slope_intercept(y, probs)
        cal_rows.append({
            "model_variant": vname,
            "scope": "POOLED",
            "n_eval": int(len(y)),
            "obs_prevalence": round(float(y.mean()), 4),
            "mean_pred": round(float(probs.mean()), 4),
            "brier_score": round(float(brier_score_loss(y, probs)), 4),
            "ece_10bin": round(compute_ece_quantile(y, probs), 4),
            "cal_slope": round(sl, 4),
            "cal_intercept": round(ic, 4),
        })
        if vname in ("M5_Raw_Balanced", "M5_Nested_Platt"):
            for g in unique_genes:
                gm = genes_arr == g
                slg, icg = calibration_slope_intercept(y[gm], probs[gm])
                cal_rows.append({
                    "model_variant": vname,
                    "scope": g,
                    "n_eval": int(gm.sum()),
                    "obs_prevalence": round(float(y[gm].mean()), 4),
                    "mean_pred": round(float(probs[gm].mean()), 4),
                    "brier_score": round(float(brier_score_loss(y[gm], probs[gm])), 4),
                    "ece_10bin": round(compute_ece_quantile(y[gm], probs[gm]), 4),
                    "cal_slope": round(slg, 4) if np.isfinite(slg) else float("nan"),
                    "cal_intercept": round(icg, 4) if np.isfinite(icg) else float("nan"),
                })
    pd.DataFrame(cal_rows).to_csv(TABLES_DIR / "model_calibration_summary.csv", index=False)

    # Empirical Likelihood Ratio (LR) tables for M5_Nested_Platt & M3_Clean_Phylo_Platt
    lr_rows = compute_likelihood_ratio_table(y, m5_oof_platt, "M5_Nested_Platt")
    lr_rows += compute_likelihood_ratio_table(y, m3_oof_platt, "M3_Clean_Phylo_Platt")
    lr_df = pd.DataFrame(lr_rows)
    lr_df.to_csv(TABLES_DIR / "model_likelihood_ratios.csv", index=False)

    # Map M3_Clean_Phylo_Platt score bands strictly to LR-justified points
    m3_band_pts: Dict[str, int] = {}
    for _, lr_r in lr_df[lr_df["model"] == "M3_Clean_Phylo_Platt"].iterrows():
        lbl = str(lr_r["score_band"])
        svi = str(lr_r["svi_lr_band"])
        if "(+2)" in svi:
            m3_band_pts[lbl] = 2
        elif "(+1)" in svi:
            m3_band_pts[lbl] = 1
        elif "(-2)" in svi:
            m3_band_pts[lbl] = -2
        elif "(-1)" in svi:
            m3_band_pts[lbl] = -1
        else:
            m3_band_pts[lbl] = 0

    # Score ALL variants in df (incl. VUS & Conflicting) strictly with OOF LOGO model for their gene!
    # Zero residue overlap between the scoring model and the scored gene's labeled ClinVar variants.
    oof_all_m5_raw = np.zeros(len(df), dtype=np.float64)
    oof_all_m5_cal = np.zeros(len(df), dtype=np.float64)
    oof_all_m3_cal = np.zeros(len(df), dtype=np.float64)
    for g in unique_genes:
        gmask = (df["gene"] == g).values
        bm5, pm5 = fold_models_m5_cal[g]
        raw5 = bm5.predict_proba(df.loc[gmask, FEATURE_SETS["M5_Gated_Phylo_Holo3D"]])[:, 1]
        oof_all_m5_raw[gmask] = raw5
        oof_all_m5_cal[gmask] = apply_platt(pm5, raw5)

        bm3, pm3 = fold_models_m3_cal[g]
        raw3 = bm3.predict_proba(df.loc[gmask, FEATURE_SETS["M3_Clean_Phylo"]])[:, 1]
        oof_all_m3_cal[gmask] = apply_platt(pm3, raw3)

    df["pred_M5_Gated_Phylo_Holo3D"] = oof_all_m5_raw
    df["pred_M5_oof_calibrated"] = oof_all_m5_cal
    df["pred_M3_oof_calibrated"] = oof_all_m3_cal

    # Also attach raw OOF predictions for M1–M4 on benchmark variants so Stage 05 never retrains!
    for mname in ["M1_Biochem", "M2_Paralog_MSA", "M3_Clean_Phylo", "M4_Naive_AF3D"]:
        bmap = dict(zip(zip(bench["gene"], bench["pos_grch38"], bench["ref"], bench["alt"]), oof_preds[mname]))
        df[f"pred_{mname}"] = [
            bmap.get((g, p, r, a), np.nan)
            for g, p, r, a in zip(df["gene"], df["pos_grch38"], df["ref"], df["alt"])
        ]

    # Track whether a VUS shares an amino acid residue with a labeled ClinVar benchmark variant (transparency)
    bench_sites = set(zip(bench["gene"].astype(str), bench["aa_pos"].astype(int)))
    blb_count_at_site = (
        bench[bench["clnsig_category"] == "Benign_LB"]
        .groupby(["gene", "aa_pos"])
        .size()
        .to_dict()
    )
    blb_count_at_site = {(str(k[0]), int(k[1])): int(v) for k, v in blb_count_at_site.items()}
    df["shares_residue_with_labeled_clinvar"] = [
        (str(g), int(pos)) in bench_sites for g, pos in zip(df["gene"], df["aa_pos"])
    ]

    # Benchmark summary table with 3-level Bootstrap CIs + Macro-Gene AUROC
    bm_rows = []
    for mname in list(FEATURE_SETS.keys()) + ["M6_AlphaMissense_Ref"]:
        scores = oof_preds[mname]
        if mname == "M6_AlphaMissense_Ref":
            yt, sc, gr, gg = y[am_valid_mask], scores[am_valid_mask], res_groups[am_valid_mask], genes_arr[am_valid_mask]
        else:
            yt, sc, gr, gg = y, scores, res_groups, genes_arr

        auc, v_lo, v_hi = bootstrap_auc_ci(yt, sc)
        r_lo, r_hi = cluster_bootstrap_auc_ci(yt, sc, gr)
        g_lo, g_hi = cluster_bootstrap_auc_ci(yt, sc, gg)
        per_g_aucs = [float(roc_auc_score(yt[gg == g], sc[gg == g])) for g in unique_genes if len(np.unique(yt[gg == g])) == 2]
        ap = float(average_precision_score(yt, sc))
        brier = float(brier_score_loss(yt, sc))
        ece = compute_ece_quantile(yt, sc)
        bm_rows.append({
            "model": mname,
            "n_eval": int(len(yt)),
            "n_plp": int(yt.sum()),
            "n_blb": int((1 - yt).sum()),
            "auroc": round(auc, 4),
            "auroc_ci_lo": round(v_lo, 4),
            "auroc_ci_hi": round(v_hi, 4),
            "residue_ci_lo": round(r_lo, 4),
            "residue_ci_hi": round(r_hi, 4),
            "gene_ci_lo": round(g_lo, 4),
            "gene_ci_hi": round(g_hi, 4),
            "macro_gene_auroc": round(float(np.mean(per_g_aucs)), 4),
            "macro_gene_auroc_sd": round(float(np.std(per_g_aucs, ddof=1)), 4),
            "auprc": round(ap, 4),
            "brier_score": round(brier, 4),
            "ece_10bin": round(ece, 4),
        })
        print(
            f"  [LOGO] {mname:24s} AUROC={auc:.4f} (varCI {v_lo:.4f}-{v_hi:.4f} | geneCI {g_lo:.4f}-{g_hi:.4f} | "
            f"macro={np.mean(per_g_aucs):.4f}) | Brier={brier:.4f}",
            flush=True,
        )

    bm_df = pd.DataFrame(bm_rows)
    bm_df.to_csv(TABLES_DIR / "logo_model_benchmark.csv", index=False)

    # Pairwise paired bootstrap comparisons (FIXED two-sided p-floor = 2/(N_BOOT+1)!)
    pairs = [
        ("M3_Clean_Phylo", "M2_Paralog_MSA", "H1: Ortholog-clean vs paralog-mixed MSA (AUROC contrast)"),
        ("M5_Gated_Phylo_Holo3D", "M3_Clean_Phylo", "H3/H4: Adding gated Holo-3D to clean phylo"),
        ("M5_Gated_Phylo_Holo3D", "M4_Naive_AF3D", "H3: Gating + wwPDB Holo vs naive AF C-beta"),
        ("M6_AlphaMissense_Ref", "M5_Gated_Phylo_Holo3D", "External DL vs white-box M5"),
    ]
    two_sided_floor = 2.0 / (N_BOOT + 1)
    pw_rows = []
    for a, b, desc in pairs:
        if "AlphaMissense" in a or "AlphaMissense" in b:
            yt, sa, sb = y[am_valid_mask], oof_preds[a][am_valid_mask], oof_preds[b][am_valid_mask]
        else:
            yt, sa, sb = y, oof_preds[a], oof_preds[b]
        d_auc, ci_lo, ci_hi, p_val = paired_bootstrap_delta_auc(yt, sa, sb)
        pw_rows.append({
            "comparison": f"{a} vs {b}",
            "hypothesis": desc,
            "n_eval": int(len(yt)),
            "delta_auroc": round(d_auc, 4),
            "ci_lo": round(ci_lo, 4),
            "ci_hi": round(ci_hi, 4),
            "paired_bootstrap_p": round(p_val, 5),
            "p_floor_note": f"<= {two_sided_floor:.4f}" if p_val <= two_sided_floor + 1e-12 else "exact",
        })
    pw_df = pd.DataFrame(pw_rows)
    pw_df.to_csv(TABLES_DIR / "logo_pairwise_tests.csv", index=False)

    # Per-gene LOGO AUROC performance
    pg_rows = []
    for g in unique_genes:
        gm = (bench["gene"] == g).values
        yt = y[gm]
        row = {"gene": g, "n_plp": int(yt.sum()), "n_blb": int((1 - yt).sum()), "n_total": int(gm.sum())}
        for mname in list(FEATURE_SETS.keys()) + ["M6_AlphaMissense_Ref"]:
            sc = oof_preds[mname][gm]
            valid = ~np.isnan(sc)
            row[f"auroc_{mname}"] = (
                round(float(roc_auc_score(yt[valid], sc[valid])), 4)
                if valid.sum() > 0 and len(np.unique(yt[valid])) == 2
                else float("nan")
            )
        pg_rows.append(row)
    pd.DataFrame(pg_rows).to_csv(TABLES_DIR / "per_gene_logo_performance.csv", index=False)

    # Zero-Double-Counting Research Priority Triage (all variants, strict OOF LOGO scores)
    triage_dicts = [assign_research_priority_no_double_count(r, m3_band_pts, blb_count_at_site) for _, r in df.iterrows()]
    triage_df = pd.DataFrame(triage_dicts)
    for col in triage_df.columns:
        df[col] = triage_df[col].values

    df.to_csv(PROC_DIR / "clinvar_5gene_annotated.csv", index=False)

    vus_df = df[df["clnsig_category"] == "VUS"].copy()
    vus_df = vus_df.sort_values(
        ["research_priority_tier", "research_priority_score"], ascending=[True, False]
    ).reset_index(drop=True)
    vus_df.to_csv(TABLES_DIR / "clinvar_vus_prioritized_full.csv", index=False)

    top_cands = []
    for g in unique_genes:
        sub = vus_df[vus_df["gene"] == g].sort_values(
            ["research_priority_tier", "research_priority_score"], ascending=[True, False]
        ).head(5)
        top_cands.append(sub)
    top_df = pd.concat(top_cands, ignore_index=True)
    keep_cols = [
        "gene", "protein_variant", "pos_grch38", "ref", "alt", "review_stars",
        "shannon_entropy", "ml_rate", "plddt", "d_direct_func_A", "d_partner_A",
        "d_func_3d_A", "d_func_target_type", "d_func_source_pdb",
        "research_priority_score", "am_pathogenicity", "am_class",
        "research_priority_tier", "structural_context_summary",
        "exploratory_evo_only_code", "independent_struct_hotspot_flag",
        "shares_residue_with_labeled_clinvar", "disease",
    ]
    top_df[keep_cols].to_csv(TABLES_DIR / "top_actionable_vus_candidates.csv", index=False)

    vus_am = vus_df.dropna(subset=["am_pathogenicity"])
    rho_vus, p_vus = spearmanr(vus_am["research_priority_score"], vus_am["am_pathogenicity"])
    tier_counts = vus_df["research_priority_tier"].value_counts().to_dict()
    tier_by_gene = pd.crosstab(vus_df["gene"], vus_df["research_priority_tier"]).to_dict(orient="index")

    # ==========================================================================
    # Independent 2-Gene External Validation (VHL + MLH1 — UNTOUCHED by training!)
    # ==========================================================================
    ext_summary_rows: List[Dict[str, Any]] = []
    ext_clin_path = PROC_DIR / "clinvar_external_missense_canonical.csv"
    ext_phylo_path = PROC_DIR / "per_residue_phylo_features_external.csv"
    ext_3d_path = PROC_DIR / "per_residue_3d_features_external.csv"
    if ext_clin_path.exists() and ext_phylo_path.exists() and ext_3d_path.exists():
        ext_clin = pd.read_csv(ext_clin_path)
        ext_phylo = pd.read_csv(ext_phylo_path)
        ext_3d = pd.read_csv(ext_3d_path)
        ext_df = _add_engineered_features(ext_clin, ext_phylo, ext_3d, include_paralog=False)
        ext_bench = ext_df[ext_df["clnsig_category"].isin(["Pathogenic_LP", "Benign_LB"])].copy().reset_index(drop=True)
        ye = (ext_bench["clnsig_category"] == "Pathogenic_LP").astype(int).values
        eg = ext_bench["gene"].values
        eres = (ext_bench["gene"].astype(str) + ":" + ext_bench["aa_pos"].astype(str)).values

        # Fit final frozen 5-gene M5 + Platt calibrator (and M1, M3, M4) strictly on primary bench
        ext_models = ["M1_Biochem", "M3_Clean_Phylo", "M4_Naive_AF3D", "M5_Gated_Phylo_Holo3D"]
        ext_preds: Dict[str, np.ndarray] = {}
        for mname in ext_models:
            cols = FEATURE_SETS[mname]
            if mname == "M5_Gated_Phylo_Holo3D":
                base_full, platt_full, _ = fit_nested_calibrators(bench[cols], y, genes_arr)
                ext_preds[mname] = apply_platt(platt_full, base_full.predict_proba(ext_bench[cols])[:, 1])
                ext_bench["pred_M5_ext_raw"] = base_full.predict_proba(ext_bench[cols])[:, 1]
                ext_bench["pred_M5_ext_platt"] = ext_preds[mname]
            else:
                pipe_full = make_logreg_pipeline()
                pipe_full.fit(bench[cols], y)
                ext_preds[mname] = pipe_full.predict_proba(ext_bench[cols])[:, 1]
            ext_bench[f"pred_{mname}"] = ext_preds[mname]

        ext_preds["M6_AlphaMissense_Ref"] = ext_bench["am_pathogenicity"].values
        ext_bench.to_csv(PROC_DIR / "clinvar_external_annotated.csv", index=False)

        print(f"\n[Stage 04] External Validation (UNTOUCHED): n={len(ext_bench)} (P/LP={int(ye.sum())}, B/LB={int((1-ye).sum())})", flush=True)
        for mname in ext_models + ["M6_AlphaMissense_Ref"]:
            sc_all = ext_preds[mname]
            valid = ~np.isnan(sc_all)
            yt, sc, gr = ye[valid], sc_all[valid], eres[valid]
            if len(np.unique(yt)) == 2:
                auc, lo, hi = bootstrap_auc_ci(yt, sc)
                rlo, rhi = cluster_bootstrap_auc_ci(yt, sc, gr)
                ap = float(average_precision_score(yt, sc))
                br = float(brier_score_loss(yt, sc))
                ec = compute_ece_quantile(yt, sc)
            else:
                auc = lo = hi = rlo = rhi = ap = br = ec = float("nan")
            ext_summary_rows.append({
                "scope": "POOLED_EXT",
                "model": mname,
                "n_eval": int(len(yt)),
                "n_plp": int(yt.sum()),
                "n_blb": int((1 - yt).sum()),
                "auroc": round(auc, 4),
                "auroc_ci_lo": round(lo, 4),
                "auroc_ci_hi": round(hi, 4),
                "residue_ci_lo": round(rlo, 4),
                "residue_ci_hi": round(rhi, 4),
                "auprc": round(ap, 4),
                "brier_score": round(br, 4),
                "ece_10bin": round(ec, 4),
            })
            if mname in ("M3_Clean_Phylo", "M5_Gated_Phylo_Holo3D", "M6_AlphaMissense_Ref"):
                print(f"  [EXT POOLED] {mname:24s} AUROC={auc:.4f} (95% CI {lo:.4f}-{hi:.4f}) | Brier={br:.4f} | ECE={ec:.4f}", flush=True)

            # Per-gene external metrics
            for g in sorted(np.unique(eg)):
                gm = (eg == g) & valid
                ytg, scg = ye[gm], sc_all[gm]
                if len(np.unique(ytg)) == 2:
                    aucg, log, hig = bootstrap_auc_ci(ytg, scg, n_boot=1000)
                    apg = float(average_precision_score(ytg, scg))
                    brg = float(brier_score_loss(ytg, scg))
                    ecg = compute_ece_quantile(ytg, scg)
                else:
                    aucg = log = hig = apg = brg = ecg = float("nan")
                ext_summary_rows.append({
                    "scope": g,
                    "model": mname,
                    "n_eval": int(len(ytg)),
                    "n_plp": int(ytg.sum()),
                    "n_blb": int((1 - ytg).sum()),
                    "auroc": round(aucg, 4) if np.isfinite(aucg) else float("nan"),
                    "auroc_ci_lo": round(log, 4) if np.isfinite(log) else float("nan"),
                    "auroc_ci_hi": round(hig, 4) if np.isfinite(hig) else float("nan"),
                    "residue_ci_lo": float("nan"),
                    "residue_ci_hi": float("nan"),
                    "auprc": round(apg, 4) if np.isfinite(apg) else float("nan"),
                    "brier_score": round(brg, 4) if np.isfinite(brg) else float("nan"),
                    "ece_10bin": round(ecg, 4) if np.isfinite(ecg) else float("nan"),
                })
        pd.DataFrame(ext_summary_rows).to_csv(TABLES_DIR / "external_validation_summary.csv", index=False)

    # Emit Single Source of Truth JSON (key_metrics.json + synced pipeline_summary_metrics.json)
    ch1_df = pd.read_csv(TABLES_DIR / "ch1_coordinate_forensics_summary.csv")
    par_df = pd.read_csv(TABLES_DIR / "paralog_conservation_audit.csv")
    lba_df = pd.read_csv(TABLES_DIR / "phylo_trimming_lba_audit.csv")
    sup_df = pd.read_csv(TABLES_DIR / "structural_superposition_summary.csv")
    trap_df = pd.read_csv(TABLES_DIR / "structural_traps_audit.csv")

    ext_m5 = next((r for r in ext_summary_rows if r["scope"] == "POOLED_EXT" and r["model"] == "M5_Gated_Phylo_Holo3D"), {})
    ext_m6 = next((r for r in ext_summary_rows if r["scope"] == "POOLED_EXT" and r["model"] == "M6_AlphaMissense_Ref"), {})

    m5_row = bm_df.loc[bm_df["model"] == "M5_Gated_Phylo_Holo3D"].iloc[0]
    summary: Dict[str, Any] = {
        "schema_version": "2.0",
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
        "logo_auroc_M5_Gated_Phylo_Holo3D": float(m5_row["auroc"]),
        "logo_auroc_M5_var_ci_lo": float(m5_row["auroc_ci_lo"]),
        "logo_auroc_M5_var_ci_hi": float(m5_row["auroc_ci_hi"]),
        "logo_auroc_M5_gene_ci_lo": float(m5_row["gene_ci_lo"]),
        "logo_auroc_M5_gene_ci_hi": float(m5_row["gene_ci_hi"]),
        "logo_macro_gene_auroc_M5": float(m5_row["macro_gene_auroc"]),
        "logo_auroc_M6_AlphaMissense_Ref": float(bm_df.loc[bm_df["model"] == "M6_AlphaMissense_Ref", "auroc"].iloc[0]),
        "m5_brier_raw": round(brier_raw, 4),
        "m5_ece_raw": round(ece_raw, 4),
        "m5_brier_platt": round(brier_platt, 4),
        "m5_ece_platt": round(ece_platt, 4),
        "m5_brier_iso": round(brier_iso, 4),
        "m5_ece_iso": round(ece_iso, 4),
        "vus_spearman_m5_vs_alphamissense": round(float(rho_vus), 4),
        "vus_spearman_p": float(p_vus),
        "vus_tier_counts": {k: int(v) for k, v in tier_counts.items()},
        "vus_tier_by_gene": tier_by_gene,
        "double_counting_audit": "NONE_STRUCT_EXCLUDED_FROM_EVO_SCORE",
        "vus_scoring_mode": "strict_out_of_fold_logo_calibrated",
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
        "external_n_eval": int(ext_m5.get("n_eval", 0)),
        "external_n_plp": int(ext_m5.get("n_plp", 0)),
        "external_n_blb": int(ext_m5.get("n_blb", 0)),
        "external_auroc_M5": float(ext_m5.get("auroc", float("nan"))),
        "external_brier_M5": float(ext_m5.get("brier_score", float("nan"))),
        "external_ece_M5": float(ext_m5.get("ece_10bin", float("nan"))),
        "external_auroc_M6": float(ext_m6.get("auroc", float("nan"))),
    }
    (TABLES_DIR / "key_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (TABLES_DIR / "pipeline_summary_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== RESEARCH PRIORITY TIER COUNTS (ZERO DOUBLE-COUNTING, RUO) ===")
    for k, v in sorted(tier_counts.items()):
        print(f"  {k}: {v} ({100*v/len(vus_df):.1f}%)")
    print(f"  Calibrated OOF LOGO M5 vs AlphaMissense Spearman rho on VUS: {rho_vus:.4f} (n={len(vus_am)})")
    print("\n[DONE] Stage 04 complete.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
