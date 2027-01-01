#!/usr/bin/env python3
"""
Stage 05: Generate 4 Publication-Grade Q1 Figures (300 DPI PNG + Vector SVG).
Uses the colorblind-safe Okabe-Ito palette and reads ALL model predictions directly
from Stage 04 CSV outputs (zero duplicate model training inside plotting code).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from sklearn.calibration import calibration_curve
from sklearn.metrics import roc_auc_score, roc_curve

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw"
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
FIG_DIR = REPO_ROOT / "results" / "figures"

OI: Dict[str, str] = {
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "orange": "#E69F00",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "yellow": "#F0E442",
    "black": "#111827",
    "slate": "#475569",
    "muted": "#94A3B8",
    "light": "#E2E8F0",
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.edgecolor": "#CBD5E1",
    "axes.linewidth": 0.9,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "legend.frameon": True,
    "legend.facecolor": "white",
    "legend.edgecolor": "#E2E8F0",
    "grid.color": "#E2E8F0",
    "grid.linewidth": 0.6,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "svg.fonttype": "none",
})


def save_fig(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{stem}.png"
    svg_path = FIG_DIR / f"{stem}.svg"
    fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.18)
    fig.savefig(svg_path, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    print(f"  [FIG] Saved {png_path.name} ({png_path.stat().st_size/1024:.1f} KB) + .svg", flush=True)


def clean_spines(ax: plt.Axes, top: bool = False, right: bool = False) -> None:
    ax.spines["top"].set_visible(top)
    ax.spines["right"].set_visible(right)


def make_fig1() -> None:
    """Figure 1: Phylogenetic LBA / Over-Trimming Audit (H2) & Paralog Contamination Trap (H1)."""
    lba = pd.read_csv(TABLES_DIR / "phylo_trimming_lba_audit.csv")
    par = pd.read_csv(TABLES_DIR / "paralog_conservation_audit.csv")
    phylo = pd.read_csv(PROC_DIR / "per_residue_phylo_features.csv")

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.8), gridspec_kw={"height_ratios": [1.0, 1.05]})
    fig.suptitle(
        "Phylogenetic LBA / Over-Trimming Stress-Test and Paralog Contamination Audit (MAFFT L-INS-i + IQ-TREE2)",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
        color=OI["black"],
    )

    # Panel A: Dual node-support & PI-site retention across IQ-TREE2 designs
    ax = axes[0, 0]
    short_names = [
        f"Ref\n(Proximal\nSmartGap, n={int(lba['n_tips'].iloc[0])})",
        f"LBA\n(Distant\nPoisson, n={int(lba['n_tips'].iloc[1])})",
        f"Distant\nOutgroup\n(MFP, n={int(lba['n_tips'].iloc[2])})",
        f"Over-Trim\n(>=95% Occ\nn={int(lba['n_tips'].iloc[3])})",
    ]
    x = np.arange(len(lba))
    w = 0.27
    b1 = ax.bar(x - w, lba["pct_pi_retained"], w, color=OI["sky"], label="PI Sites Retained (%)")
    b2 = ax.bar(x, lba["mean_ufboot"], w, color=OI["blue"], label="Mean UFBoot (%)")
    b3 = ax.bar(x + w, lba["mean_sh_alrt"], w, color=OI["vermilion"], label="Mean SH-aLRT (%)")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 1.5, f"{h:.0f}", ha="center", va="bottom", fontsize=7.0, color=OI["black"])
    ax.set_xticks(x)
    ax.set_xticklabels(short_names, fontsize=7.6)
    ax.set_ylim(0, 116)
    ax.set_ylabel("Percentage (%)")
    ax.set_title("A. TP53/TP63/TP73 Trimming & Outgroup Support Metrics", loc="left")
    ax.axhline(95, color=OI["blue"], ls="--", lw=0.8, alpha=0.6)
    ax.axhline(80, color=OI["vermilion"], ls=":", lw=0.9, alpha=0.7)
    ax.legend(loc="lower left", ncol=3, fontsize=7.2)
    ax.grid(axis="y", alpha=0.6)
    clean_spines(ax)

    # Panel B: Branch-length saturation
    ax = axes[0, 1]
    ing_bl = lba["median_ingroup_tip_bl"].values
    ch_bl = lba["chordate_outgroup_bl"].values
    dr_bl = lba["drosophila_outgroup_bl"].values
    y_pos = np.arange(len(lba))
    ax.barh(y_pos - 0.18, ing_bl, height=0.34, color=OI["green"], label="Median Ingroup Tip BL")
    ch_plot = np.nan_to_num(ch_bl, nan=0.0)
    ax.barh(y_pos + 0.18, ch_plot, height=0.34, color=OI["orange"], label="Proximal Chordate Outgroup BL")
    for i, val in enumerate(dr_bl):
        if not np.isnan(val):
            ax.scatter([val], [y_pos[i] + 0.18], color=OI["vermilion"], s=85, zorder=5, marker="D", label="Drosophila p53 Outgroup BL" if i == 1 else "")
            ax.text(val, y_pos[i] - 0.06, f"Dros={val:.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=OI["vermilion"])
    for i, val in enumerate(ch_plot):
        if val > 0:
            ax.text(val + 0.06, y_pos[i] + 0.18, f"{val:.2f}", va="center", fontsize=7.3, color=OI["black"])
    ax.set_yticks(y_pos)
    ax.set_yticklabels(["Ref (MFP)", "LBA (Poisson)", "Distant (MFP)", "Over-Trim"], fontsize=8.5)
    ax.set_xlim(0, 5.55)
    ax.invert_yaxis()
    ax.set_xlabel("Substitutions per Site (Terminal Branch Length)")
    ax.set_title("B. Outgroup Branch-Length Saturation (LBA Risk)", loc="left")
    ax.legend(loc="lower right", fontsize=7.5)
    ax.grid(axis="x", alpha=0.6)
    clean_spines(ax)

    # Panel C: Per-gene Shannon Entropy inflation from paralog contamination (H1)
    ax = axes[1, 0]
    order = par.sort_values("mean_delta_entropy", ascending=True)
    y_g = np.arange(len(order))
    colors_g = [OI["vermilion"] if d > 0.15 else OI["orange"] if d > 0.05 else OI["blue"] for d in order["mean_delta_entropy"]]
    ax.barh(y_g, order["mean_delta_entropy"], height=0.58, color=colors_g, edgecolor="white", linewidth=0.7)
    for i, (_, r) in enumerate(order.iterrows()):
        d = r["mean_delta_entropy"]
        pct = r["pct_residues_abs_delta_ge_020"]
        ax.text(
            max(d, 0) + 0.008,
            i,
            f"+{d:.3f} bits  ({pct:.1f}% sites |ΔH|≥0.20)",
            va="center",
            ha="left",
            fontsize=7.8,
            color=OI["black"],
        )
    ax.set_yticks(y_g)
    ax.set_yticklabels([f"{r['gene']} (+{r['n_human_paralogs_added']} {'paralog' if int(r['n_human_paralogs_added']) == 1 else 'paralogs'})" for _, r in order.iterrows()], fontsize=8.5)
    ax.set_xlim(min(-0.02, float(order["mean_delta_entropy"].min()) - 0.03), float(order["mean_delta_entropy"].max()) + 0.21)
    ax.axvline(0, color=OI["slate"], lw=0.9)
    ax.set_xlabel("Mean Entropy Shift ΔH = H(Paralog-Mixed) − H(Ortholog-Clean) [bits]")
    ax.set_title("C. Paralog Contamination Inflates Site Shannon Entropy (H1)", loc="left")
    ax.grid(axis="x", alpha=0.6)
    clean_spines(ax)

    # Panel D: TP53 residue-wise entropy profile
    ax = axes[1, 1]
    tp = phylo[phylo["gene"] == "TP53"].sort_values("aa_pos")
    win = 7
    h_clean_s = tp["shannon_entropy"].rolling(win, center=True, min_periods=1).mean()
    h_par_s = tp["shannon_entropy_paralog"].rolling(win, center=True, min_periods=1).mean()
    ax.axvspan(94, 292, color=OI["sky"], alpha=0.14, label="DNA-Binding Domain (94–292)")
    ax.axvspan(325, 356, color=OI["green"], alpha=0.14, label="Tetramerization (325–356)")
    ax.plot(tp["aa_pos"], h_clean_s, color=OI["blue"], lw=1.7, label="Ortholog-Clean TP53 (7-aa mean)")
    ax.plot(tp["aa_pos"], h_par_s, color=OI["vermilion"], lw=1.5, ls="--", label="Paralog-Mixed TP53+63+73")
    ax.fill_between(tp["aa_pos"], h_clean_s, h_par_s, where=(h_par_s > h_clean_s), color=OI["vermilion"], alpha=0.18)
    ax.set_xlim(1, 393)
    ax.set_ylim(0, max(float(h_par_s.max()) + 0.4, 3.0))
    ax.set_xlabel("TP53 Canonical Residue Position (NP_000537.3 / P04637)")
    ax.set_ylabel("Shannon Entropy (bits; lower = conserved)")
    ax.set_title("D. Domain-Resolved Entropy Distortion in TP53", loc="left")
    ax.legend(loc="upper center", ncol=2, fontsize=7.4)
    ax.grid(alpha=0.5)
    clean_spines(ax)

    fig.subplots_adjust(left=0.09, right=0.97, top=0.91, bottom=0.08, hspace=0.38, wspace=0.29)
    save_fig(fig, "fig1_phylo_lba_paralog_audit")


def make_fig2() -> None:
    """Figure 2: AlphaFold pLDDT/PAE IDR Trap, GRIN2B TM Paradox, Kabsch RMSD & CMH-Stratified Holo Enrichment."""
    panel = pd.read_csv(PROC_DIR / "gene_panel_manifest.csv")
    brca_ver = int(panel.loc[panel["gene"] == "BRCA1", "alphafold_version"].iloc[0])
    s3d = pd.read_csv(PROC_DIR / "per_residue_3d_features.csv")
    sup = pd.read_csv(TABLES_DIR / "structural_superposition_summary.csv")
    traps = pd.read_csv(TABLES_DIR / "structural_traps_audit.csv")
    clin = pd.read_csv(PROC_DIR / "clinvar_5gene_annotated.csv")
    holo_strat = pd.read_csv(TABLES_DIR / "holo_enrichment_stratified.csv")
    cmh_row = holo_strat[holo_strat["analysis"] == "cmh_stratified_by_gene"].iloc[0]

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 8.8))
    fig.suptitle(
        f"AlphaFold DB v{brca_ver} pLDDT/PAE Quality Gating vs. Experimental wwPDB Holo-Complex Mapping (H3)",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
        color=OI["black"],
    )

    # Panel A: BRCA1 PAE matrix (dynamic AF version; RING label shifted right away from y-axis)
    ax = axes[0, 0]
    pae_path = RAW_DIR / f"AF-P38398-F1-predicted_aligned_error_v{brca_ver}.json"
    pae_raw = json.loads(pae_path.read_text(encoding="utf-8"))
    if isinstance(pae_raw, list):
        pae_raw = pae_raw[0]
    mat = np.array(pae_raw["predicted_aligned_error"], dtype=np.float32)
    step = 6
    mat_ds = mat[::step, ::step]
    im = ax.imshow(mat_ds, cmap="viridis_r", vmin=0, vmax=30, origin="upper", extent=[1, len(mat), len(mat), 1])
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("PAE (Å; lower = confident)", fontsize=8.0)

    rect_ring = mpatches.Rectangle((1, 1), 108, 108, fill=False, edgecolor=OI["vermilion"], lw=1.6)
    ax.add_patch(rect_ring)
    ax.text(145, 70, "RING\n(1–109)", ha="left", va="center", color=OI["vermilion"], fontsize=8.0, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", alpha=0.85, edgecolor="none"))

    rect_brct = mpatches.Rectangle((1646, 1646), 213, 213, fill=False, edgecolor=OI["vermilion"], lw=1.6)
    ax.add_patch(rect_brct)
    ax.text(1752, 1595, "BRCT", ha="center", va="bottom", color=OI["vermilion"], fontsize=8.0, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.85, edgecolor="none"))

    brca_trap = traps[traps["gene"] == "BRCA1"].iloc[0]
    ax.text(
        930, 930,
        f"Central IDR\n({brca_trap['pct_idr_res']:.0f}% pLDDT<50)\n{int(brca_trap['idr_res_with_naive_contacts_ge4'])} res w/ false\nCβ contacts ≥4",
        ha="center", va="center", color="white", fontsize=8.0, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor=OI["black"], alpha=0.68, edgecolor="none"),
    )
    ax.set_xlabel("BRCA1 Scored Residue (1–1,863)")
    ax.set_ylabel("BRCA1 Aligned Residue")
    ax.set_title(f"A. BRCA1 AlphaFold v{brca_ver} PAE Matrix & IDR Trap", loc="left")

    # Panel B: GRIN2B Transmembrane/Pore pLDDT profile
    ax = axes[0, 1]
    g2 = s3d[s3d["gene"] == "GRIN2B"].sort_values("aa_pos")
    in_seg = False
    seg_s = 0
    for _, row in g2.iterrows():
        if row["is_tm_or_pore"] and not in_seg:
            seg_s = int(row["aa_pos"])
            in_seg = True
        elif not row["is_tm_or_pore"] and in_seg:
            ax.axvspan(seg_s, int(row["aa_pos"]), color=OI["orange"], alpha=0.28, label="TM / Pore" if seg_s < 600 else "")
            in_seg = False
    ax.plot(g2["aa_pos"], g2["plddt"], color=OI["blue"], lw=1.15, label=f"AlphaFold v{brca_ver} pLDDT")
    ax.axhline(70, color=OI["green"], ls="--", lw=0.9, label="Confidence Gate (pLDDT=70)")
    ax.axhline(50, color=OI["vermilion"], ls=":", lw=0.9, label="IDR Threshold (pLDDT=50)")

    g2_var = clin[(clin["gene"] == "GRIN2B") & (clin["clnsig_category"] == "Pathogenic_LP")]
    tm_plp = g2_var[g2_var["is_tm_or_pore"] == True]["n_cb_naive_8A"]
    gl_plp = g2_var[(g2_var["is_tm_or_pore"] == False) & (g2_var["plddt"] >= 70)]["n_cb_naive_8A"]
    ax.text(
        1180, 93,
        f"GRIN2B P/LP Mean Cβ:\nTM/Pore: {tm_plp.mean():.1f} (n={len(tm_plp)})\nGlobular: {gl_plp.mean():.1f} (n={len(gl_plp)})",
        ha="center", va="top", fontsize=7.6,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=OI["orange"], lw=1.1),
    )
    ax.set_xlim(1, 1484)
    ax.set_ylim(18, 103)
    ax.set_xlabel("GRIN2B Canonical Residue Position (Q13224)")
    ax.set_ylabel("AlphaFold pLDDT Score")
    ax.set_title("B. GRIN2B TM/Pore Topology & Burial Profile", loc="left")
    ax.legend(loc="lower left", fontsize=7.2)
    ax.grid(alpha=0.5)
    clean_spines(ax)

    # Panel C: Kabsch 3D Superposition RMSD across all 6 primary wwPDB complexes
    ax = axes[1, 0]
    sup_ord = sup.sort_values("kabsch_rmsd_A", ascending=True)
    y_s = np.arange(len(sup_ord))
    bar_cols = [OI["green"] if r < 1.0 else OI["blue"] if r < 2.0 else OI["orange"] for r in sup_ord["kabsch_rmsd_A"]]
    ax.barh(y_s, sup_ord["kabsch_rmsd_A"], height=0.58, color=bar_cols)
    for i, (_, r) in enumerate(sup_ord.iterrows()):
        ax.text(r["kabsch_rmsd_A"] + 0.05, i, f"{r['kabsch_rmsd_A']:.2f} Å  (n={int(r['n_aligned_ca'])} Cα)", va="center", fontsize=7.8, color=OI["black"])
    ax.set_yticks(y_s)
    ax.set_yticklabels([f"{r['gene']} · {r['pdb_id']} ({r['best_chain']})" for _, r in sup_ord.iterrows()], fontsize=8.4)
    ax.set_xlim(0, float(sup_ord["kabsch_rmsd_A"].max()) + 1.05)
    ax.axvline(2.0, color=OI["slate"], ls="--", lw=0.8, alpha=0.7, label="2.0 Å High-Fidelity Benchmark")
    ax.set_xlabel(f"Kabsch SVD Cα RMSD: Experimental wwPDB vs. AlphaFold v{brca_ver} (Å)")
    ax.set_title("C. Rigid-Body 3D Superposition Across 6 Holo Complexes", loc="left")
    ax.legend(loc="lower right", fontsize=7.6)
    ax.grid(axis="x", alpha=0.6)
    clean_spines(ax)

    # Panel D: Non-self holo enrichment (<=6 Å) with per-gene OR & CMH stratified annotation
    ax = axes[1, 1]
    xg = np.arange(len(traps))
    w = 0.36
    ax.bar(xg - w / 2, traps["plp_within_6A_pct"], w, color=OI["vermilion"], label="ClinVar P/LP ≤ 6 Å (non-self)")
    ax.bar(xg + w / 2, traps["blb_within_6A_pct"], w, color=OI["blue"], label="ClinVar B/LB ≤ 6 Å (non-self)")
    per_g_or = holo_strat[holo_strat["analysis"] == "per_gene_fisher"].set_index("scope")
    for i, (_, r) in enumerate(traps.iterrows()):
        g = r["gene"]
        ax.text(i - w / 2, r["plp_within_6A_pct"] + 1.0, f"{r['plp_within_6A_pct']:.0f}%", ha="center", va="bottom", fontsize=7.2, color=OI["vermilion"], fontweight="bold")
        ax.text(i + w / 2, r["blb_within_6A_pct"] + 1.0, f"{r['blb_within_6A_pct']:.0f}%", ha="center", va="bottom", fontsize=7.2, color=OI["blue"])
        if g in per_g_or.index:
            or_v = per_g_or.loc[g, "odds_ratio"]
            or_txt = "OR=∞" if not np.isfinite(or_v) else f"OR={or_v:.1f}"
            ax.text(i, max(r["plp_within_6A_pct"], r["blb_within_6A_pct"]) + 5.8, or_txt, ha="center", va="bottom", fontsize=6.9, color=OI["slate"])
    ax.set_xticks(xg)
    ax.set_xticklabels(traps["gene"].tolist(), fontsize=8.8)
    ax.set_ylim(0, max(float(traps["plp_within_6A_pct"].max()) + 16, 56))
    ax.set_ylabel("Share of Resolved Variants Within 6 Å (%)")
    ax.set_title(
        f"D. Holo Functional Shells (CMH OR={cmh_row['odds_ratio']:.2f}, p={cmh_row['p_value']:.1e})",
        loc="left",
    )
    ax.legend(loc="upper right", fontsize=7.3)
    ax.grid(axis="y", alpha=0.6)
    clean_spines(ax)

    fig.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.08, hspace=0.38, wspace=0.28)
    save_fig(fig, "fig2_alphafold_pae_vs_wwpdb_traps")


def make_fig3() -> None:
    """Figure 3: Strict LOGO ROC, OOF Calibration Curve, Per-Gene + External Heatmap & Dual-CI Ablation."""
    bm = pd.read_csv(TABLES_DIR / "logo_model_benchmark.csv")
    pg = pd.read_csv(TABLES_DIR / "per_gene_logo_performance.csv")
    clin = pd.read_csv(PROC_DIR / "clinvar_5gene_annotated.csv")
    cal = pd.read_csv(TABLES_DIR / "model_calibration_summary.csv")
    ext_path = TABLES_DIR / "external_validation_summary.csv"

    bench = clin[clin["clnsig_category"].isin(["Pathogenic_LP", "Benign_LB"])].copy().reset_index(drop=True)
    y = (bench["clnsig_category"] == "Pathogenic_LP").astype(int).values
    am_mask = bench["am_pathogenicity"].notna().values

    model_styles = [
        ("M1_Biochem", "M1: Biochem Only", OI["muted"], ":"),
        ("M2_Paralog_MSA", "M2: Paralog-Mixed MSA", OI["orange"], "--"),
        ("M3_Clean_Phylo", "M3: Ortholog-Clean Phylo", OI["sky"], "-."),
        ("M4_Naive_AF3D", "M4: + Naive AF3D Cβ", OI["purple"], "--"),
        ("M5_Gated_Phylo_Holo3D", "M5: Gated Phylo + Holo 3D", OI["blue"], "-"),
        ("M6_AlphaMissense_Ref", "M6: AlphaMissense (Ext)", OI["green"], "-"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(14.2, 9.0))
    fig.suptitle(
        f"Strict Leave-One-Gene-Out (K=5) Benchmark, Calibration & External Validation (n={len(bench):,} Primary Variants)",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
        color=OI["black"],
    )

    # Panel A: ROC Curves (read directly from saved OOF predictions — zero duplicate training!)
    ax = axes[0, 0]
    for mkey, mlbl, col, ls in model_styles:
        if mkey == "M6_AlphaMissense_Ref":
            yt, sc = y[am_mask], bench["am_pathogenicity"].values[am_mask]
        else:
            yt, sc = y, bench[f"pred_{mkey}"].values
        fpr, tpr, _ = roc_curve(yt, sc)
        auc = roc_auc_score(yt, sc)
        lw = 2.2 if mkey in ("M5_Gated_Phylo_Holo3D", "M6_AlphaMissense_Ref") else 1.4
        ax.plot(fpr, tpr, color=col, ls=ls, lw=lw, label=f"{mlbl} ({auc:.3f})")
    ax.plot([0, 1], [0, 1], color="#CBD5E1", ls=":", lw=1.0)
    ax.set_xlabel("False Positive Rate (1 − Specificity)")
    ax.set_ylabel("True Positive Rate (Sensitivity)")
    ax.set_title("A. Pooled LOGO Out-of-Fold ROC Curves", loc="left")
    ax.legend(loc="lower right", fontsize=7.3)
    ax.grid(alpha=0.5)
    clean_spines(ax)

    # Panel B: Reliability Diagram / Calibration Curve (Raw vs Nested Platt M5)
    ax = axes[0, 1]
    raw_row = cal[(cal["model_variant"] == "M5_Raw_Balanced") & (cal["scope"] == "POOLED")].iloc[0]
    pl_row = cal[(cal["model_variant"] == "M5_Nested_Platt") & (cal["scope"] == "POOLED")].iloc[0]
    pt_raw, pp_raw = calibration_curve(y, bench["pred_M5_Gated_Phylo_Holo3D"].values, n_bins=10, strategy="quantile")
    pt_pl, pp_pl = calibration_curve(y, bench["pred_M5_oof_calibrated"].values, n_bins=10, strategy="quantile")
    ax.plot([0, 1], [0, 1], color="#94A3B8", ls="--", lw=1.1, label="Perfect Calibration")
    ax.plot(pp_raw, pt_raw, "o--", color=OI["orange"], lw=1.6, markersize=5.5,
            label=f"M5 Raw Balanced (Brier={raw_row['brier_score']:.3f}, ECE={raw_row['ece_10bin']:.3f})")
    ax.plot(pp_pl, pt_pl, "s-", color=OI["blue"], lw=2.0, markersize=5.8,
            label=f"M5 Nested Platt (Brier={pl_row['brier_score']:.3f}, ECE={pl_row['ece_10bin']:.3f})")
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel("Mean Predicted Score (10 Quantile Bins)")
    ax.set_ylabel("Observed ClinVar P/LP Fraction")
    ax.set_title("B. OOF Calibration Curve (Raw vs. Nested Platt M5)", loc="left")
    ax.legend(loc="upper left", fontsize=7.4)
    ax.grid(alpha=0.5)
    clean_spines(ax)

    # Panel C: Per-Gene LOGO + External Validation (VHL, MLH1) Heatmap
    ax = axes[1, 0]
    m_cols = [f"auroc_{k}" for k, _, _, _ in model_styles]
    mat_list = [pg[m_cols].values]
    row_labels = [f"{r['gene']} ({int(r['n_plp'])}/{int(r['n_blb'])})" for _, r in pg.iterrows()]
    if ext_path.exists():
        edf = pd.read_csv(ext_path)
        for eg in sorted(g for g in edf["scope"].unique() if g != "POOLED_EXT"):
            sub = edf[edf["scope"] == eg].set_index("model")
            vals = []
            for k, _, _, _ in model_styles:
                vals.append(float(sub.loc[k, "auroc"]) if k in sub.index else np.nan)
            mat_list.append(np.array([vals]))
            n_p = int(sub["n_plp"].iloc[0])
            n_b = int(sub["n_blb"].iloc[0])
            row_labels.append(f"{eg} [EXT] ({n_p}/{n_b})")
    mat = np.vstack(mat_list)
    im = ax.imshow(mat, cmap="YlGnBu", vmin=0.55, vmax=0.99, aspect="auto")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("AUROC", fontsize=8.0)
    ax.set_xticks(np.arange(len(model_styles)))
    ax.set_xticklabels(["M1", "M2", "M3", "M4", "M5", "M6\n(AM)"], fontsize=8.4)
    ax.set_yticks(np.arange(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=8.0)
    if len(row_labels) > len(pg):
        ax.axhline(len(pg) - 0.5, color=OI["vermilion"], lw=1.6, ls="--")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if np.isnan(v):
                ax.text(j, i, "—", ha="center", va="center", color=OI["slate"], fontsize=8.0)
            else:
                tc = "white" if v >= 0.84 else OI["black"]
                ax.text(j, i, f"{v:.3f}", ha="center", va="center", color=tc, fontsize=7.5, fontweight="bold" if j >= 4 else "normal")
    ax.set_title("C. Per-Gene LOGO & Untouched External Validation AUROC", loc="left")

    # Panel D: Pooled AUROC with BOTH Variant-level CI (thick) and Gene-cluster CI (thin whisker)
    ax = axes[1, 1]
    y_m = np.arange(len(bm))
    short_m = ["M1: Biochem", "M2: Paralog MSA", "M3: Clean Phylo", "M4: + Naive AF3D", "M5: Gated+Holo3D", "M6: AlphaMissense"]
    cols_m = [OI["muted"], OI["orange"], OI["sky"], OI["purple"], OI["blue"], OI["green"]]
    g_lo = bm["auroc"] - bm["gene_ci_lo"]
    g_hi = bm["gene_ci_hi"] - bm["auroc"]
    v_lo = bm["auroc"] - bm["auroc_ci_lo"]
    v_hi = bm["auroc_ci_hi"] - bm["auroc"]
    ax.errorbar(bm["auroc"], y_m, xerr=[g_lo, g_hi], fmt="none", capsize=3.5, elinewidth=1.0, ecolor=OI["muted"], label="Gene-cluster 95% CI (K=5)", zorder=2)
    ax.errorbar(bm["auroc"], y_m, xerr=[v_lo, v_hi], fmt="o", markersize=7.5, capsize=4.5, elinewidth=2.1, ecolor=OI["black"], color=OI["black"], label="Variant-level 95% CI", zorder=3)
    for i, (val, c) in enumerate(zip(bm["auroc"], cols_m)):
        ax.scatter([val], [i], color=c, s=86, zorder=4, edgecolor=OI["black"], linewidth=0.7)
        x_txt = max(bm["auroc_ci_hi"].iloc[i], bm["gene_ci_hi"].iloc[i]) + 0.008
        ax.text(x_txt, i, f"{val:.3f} (macro {bm['macro_gene_auroc'].iloc[i]:.3f})", va="center", fontsize=7.2, color=OI["black"])
    ax.set_yticks(y_m)
    ax.set_yticklabels(short_m, fontsize=8.3)
    ax.invert_yaxis()
    ax.set_xlim(0.54, 1.12)
    ax.set_xlabel("Out-of-Fold AUROC (Variant CI + Gene-Cluster CI)")
    ax.set_title("D. Model Ablation & Dual-Level Uncertainty", loc="left")
    ax.legend(loc="lower left", fontsize=7.1)
    ax.grid(axis="x", alpha=0.6)
    clean_spines(ax)

    fig.subplots_adjust(left=0.09, right=0.97, top=0.91, bottom=0.08, hspace=0.38, wspace=0.36)
    save_fig(fig, "fig3_logo_benchmark_and_ablation")


def make_fig4() -> None:
    """Figure 4: Research Priority 2D Landscape & Per-Gene Non-Additive Tiering (RUO)."""
    vus = pd.read_csv(TABLES_DIR / "clinvar_vus_prioritized_full.csv")
    summary = json.loads((TABLES_DIR / "key_metrics.json").read_text(encoding="utf-8"))

    tier_order = [
        "Tier1_HighPriority_Assay",
        "Tier2_Elevated_Molecular_Signal",
        "Tier3_Indeterminate_VUS",
        "Tier4_Low_Molecular_Signal",
    ]
    tier_labels = {
        "Tier1_HighPriority_Assay": "Tier 1: High-Priority Assay",
        "Tier2_Elevated_Molecular_Signal": "Tier 2: Elevated Signal (≥0.65)",
        "Tier3_Indeterminate_VUS": "Tier 3: Indeterminate (0.30–0.65)",
        "Tier4_Low_Molecular_Signal": "Tier 4: Low Signal (≤0.30)",
    }
    tier_colors = {
        "Tier1_HighPriority_Assay": OI["vermilion"],
        "Tier2_Elevated_Molecular_Signal": OI["orange"],
        "Tier3_Indeterminate_VUS": OI["muted"],
        "Tier4_Low_Molecular_Signal": OI["blue"],
    }

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.9), gridspec_kw={"width_ratios": [1.30, 1.0]})
    fig.suptitle(
        f"Zero-Double-Counting Research Priority Triage Across {len(vus):,} ClinVar Missense VUS (RUO)",
        fontsize=12.4,
        fontweight="bold",
        y=0.985,
        color=OI["black"],
    )

    # Panel A: 2D Landscape — Conservation vs Calibrated OOF LOGO M5 Research Priority Score
    ax = axes[0]
    rng = np.random.default_rng(42)
    for t in reversed(tier_order):
        sub = vus[vus["research_priority_tier"] == t]
        if sub.empty:
            continue
        xvals = sub["conservation_norm"].fillna(0.0).values + rng.normal(0, 0.008, len(sub))
        yvals = sub["research_priority_score"].values
        sz = 26 if t == "Tier1_HighPriority_Assay" else 12
        alpha = 0.85 if t == "Tier1_HighPriority_Assay" else 0.40
        ax.scatter(xvals, yvals, s=sz, c=tier_colors[t], alpha=alpha, edgecolors="none", label=f"{tier_labels[t]} (n={len(sub):,})", zorder=3 if t == "Tier1_HighPriority_Assay" else 2)

    # Place 5 sentinel top-gene labels with fixed non-overlapping fan offsets so none pile up or clip
    genes_fan = [
        ("TP53", (-0.18, 0.99)),
        ("PTEN", (-0.34, 0.90)),
        ("BRCA1", (-0.18, 0.82)),
        ("GRIN2B", (-0.36, 0.72)),
        ("MSH2", (-0.18, 0.62)),
    ]
    texts = []
    for g, (dx, y_anchor) in genes_fan:
        sub = vus[(vus["gene"] == g) & (vus["research_priority_tier"] == "Tier1_HighPriority_Assay")].sort_values("research_priority_score", ascending=False)
        if sub.empty:
            sub = vus[vus["gene"] == g].sort_values("research_priority_score", ascending=False)
        top = sub.iloc[0]
        tx = float(top["conservation_norm"])
        ty = float(top["research_priority_score"])
        ax.scatter([tx], [ty], s=60, facecolor="none", edgecolor=OI["black"], lw=1.1, zorder=5)
        ax.annotate(
            f"{g} {top['protein_variant']} ({ty:.2f})",
            xy=(tx, ty),
            xytext=(max(0.32, tx + dx), y_anchor),
            fontsize=7.3,
            fontweight="bold",
            color=OI["black"],
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", alpha=0.93),
            arrowprops=dict(arrowstyle="-", color=OI["slate"], lw=0.75, shrinkA=0, shrinkB=2),
            zorder=6,
        )
    if texts:
        adjust_text(texts, ax=ax)

    ax.axhline(0.85, color=OI["vermilion"], ls="--", lw=0.9, alpha=0.7)
    ax.axhline(0.65, color=OI["orange"], ls=":", lw=0.9, alpha=0.7)
    ax.axhline(0.30, color=OI["blue"], ls="--", lw=0.9, alpha=0.7)
    ax.set_xlabel("Ortholog-Clean Conservation (1 − H / log₂20)")
    ax.set_ylabel("Calibrated OOF LOGO M5 Research Priority Score")
    ax.set_ylim(-0.02, 1.07)
    ax.set_title("A. 2D Evolutionary–Structural Prioritization Landscape", loc="left")
    ax.legend(loc="lower left", fontsize=7.2)
    ax.grid(alpha=0.45)
    clean_spines(ax)

    # Panel B: Per-gene stacked bar
    ax = axes[1]
    genes = ["TP53", "PTEN", "BRCA1", "GRIN2B", "MSH2"]
    ct = pd.crosstab(vus["gene"], vus["research_priority_tier"]).reindex(index=genes, columns=tier_order, fill_value=0)
    pct = ct.div(ct.sum(axis=1), axis=0) * 100.0
    left = np.zeros(len(genes))
    yg = np.arange(len(genes))
    for t in tier_order:
        vals = pct[t].values
        ax.barh(yg, vals, left=left, height=0.58, color=tier_colors[t], edgecolor="white", linewidth=0.8, label=tier_labels[t])
        for i, v in enumerate(vals):
            if v >= 9.0:
                ax.text(left[i] + v / 2, i, f"{v:.0f}%", ha="center", va="center", color="white" if t != "Tier3_Indeterminate_VUS" else OI["black"], fontsize=7.7, fontweight="bold")
        left += vals
    ax.set_yticks(yg)
    ax.set_yticklabels([f"{g}\n(n={int(ct.loc[g].sum()):,})" for g in genes], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of ClinVar Missense VUS (%)")
    ax.set_title(f"B. Per-Gene Research Tiers  (M5 vs. AM ρ = {summary['vus_spearman_m5_vs_alphamissense']:.3f})", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, fontsize=7.2)
    ax.grid(axis="x", alpha=0.4)
    clean_spines(ax)

    fig.subplots_adjust(left=0.07, right=0.97, top=0.88, bottom=0.19, wspace=0.25)
    save_fig(fig, "fig4_clinical_vus_3d_phylo_triage")


def main() -> int:
    print("[Stage 05] Generating 4 Q1 figures (300 DPI PNG + SVG)...", flush=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("[DONE] Stage 05 complete.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
