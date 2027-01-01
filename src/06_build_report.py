#!/usr/bin/env python3
"""
Stage 06: Build Standalone HTML Report (results/report.html) in DocOnce Tactile Black style.
Reads all summary numbers from results/tables/key_metrics.json (Single Source of Truth).
"""

from __future__ import annotations

import html
import json
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
TABLES_DIR = REPO_ROOT / "results" / "tables"
REPORT_PATH = REPO_ROOT / "results" / "report.html"


def fmt_val(v: object) -> str:
    if pd.isna(v):
        return "-"
    if isinstance(v, bool):
        return "Yes" if v else "No"
    if isinstance(v, float):
        if abs(v) == float("inf"):
            return "∞" if v > 0 else "-∞"
        if abs(v) < 0.0001 and v != 0.0:
            return f"{v:.2e}"
        if abs(v) >= 100:
            return f"{v:,.1f}"
        return f"{v:.4f}" if abs(v) < 2 else f"{v:.2f}"
    if isinstance(v, int):
        return f"{v:,}"
    return html.escape(str(v))


def df_to_html_table(df: pd.DataFrame, cols: list[tuple[str, str]]) -> str:
    present = [(k, lbl) for k, lbl in cols if k in df.columns]
    th = "".join(f"<th>{html.escape(label)}</th>" for _, label in present)
    rows = []
    for _, r in df.iterrows():
        tds = []
        for key, _ in present:
            val = r[key]
            cls = "num" if isinstance(val, (int, float)) and not isinstance(val, bool) else "txt"
            tds.append(f'<td class="{cls}">{fmt_val(val)}</td>')
        rows.append("<tr>" + "".join(tds) + "</tr>")
    return f'<div class="table-wrap"><table class="data-table"><thead><tr>{th}</tr></thead><tbody>{"".join(rows)}</tbody></table></div>'


def main() -> int:
    km = json.loads((TABLES_DIR / "key_metrics.json").read_text(encoding="utf-8"))
    ch1 = pd.read_csv(TABLES_DIR / "ch1_coordinate_forensics_summary.csv")
    orth = pd.read_csv(TABLES_DIR / "ortholog_provenance_audit.csv")
    par = pd.read_csv(TABLES_DIR / "paralog_conservation_audit.csv")
    lba = pd.read_csv(TABLES_DIR / "phylo_trimming_lba_audit.csv")
    sup = pd.read_csv(TABLES_DIR / "structural_superposition_summary.csv")
    traps = pd.read_csv(TABLES_DIR / "structural_traps_audit.csv")
    holo_strat = pd.read_csv(TABLES_DIR / "holo_enrichment_stratified.csv")
    bm = pd.read_csv(TABLES_DIR / "logo_model_benchmark.csv")
    pw = pd.read_csv(TABLES_DIR / "logo_pairwise_tests.csv")
    cal = pd.read_csv(TABLES_DIR / "model_calibration_summary.csv")
    lr_df = pd.read_csv(TABLES_DIR / "model_likelihood_ratios.csv")
    top_vus = pd.read_csv(TABLES_DIR / "top_actionable_vus_candidates.csv")
    ext_path = TABLES_DIR / "external_validation_summary.csv"
    ext_sup_path = TABLES_DIR / "external_structural_superposition.csv"

    t_ch1 = df_to_html_table(ch1, [
        ("gene", "Gene"),
        ("clinvar_geneinfo_missense_total", "ClinVar Total"),
        ("canonical_mane_missense_mapped", "MANE Mapped"),
        ("cat_Pathogenic_LP", "P/LP"),
        ("cat_Benign_LB", "B/LB"),
        ("cat_VUS", "VUS"),
        ("pitfall_overlapping_gene_outside_mane_cds", "Overlap Trap"),
        ("pitfall_alt_isoform_only_outside_mane_cds", "Alt-Isoform Trap"),
        ("af_hg38_concordance_pct", "AF hg38 %"),
    ])

    t_orth = df_to_html_table(orth, [
        ("gene", "Gene"),
        ("cohort_role", "Cohort"),
        ("n_orthologs_kept", "Kept"),
        ("n_swissprot", "Swiss-Prot"),
        ("n_trembl", "TrEMBL"),
        ("n_compara_confirmed", "Compara OK"),
        ("n_paralog_margin_excluded", "Excluded (Margin≤0)"),
        ("min_paralog_margin", "Min Margin"),
    ])

    t_par = df_to_html_table(par, [
        ("gene", "Gene"),
        ("n_orthologs", "Orthologs"),
        ("n_human_paralogs_added", "Paralogs"),
        ("mean_entropy_clean", "Mean H Clean"),
        ("mean_entropy_paralog", "Mean H Paralog"),
        ("mean_delta_entropy", "Mean ΔH (bits)"),
        ("mean_ml_rate", "Mean ML Rate"),
        ("spearman_rho_clean_vs_paralog", "Spearman ρ"),
    ])

    t_lba = df_to_html_table(lba, [
        ("design", "IQ-TREE2 Design"),
        ("n_tips", "Tips"),
        ("best_model_bic", "BIC Model"),
        ("retained_pi_sites", "PI Sites"),
        ("total_tree_length", "Tree Length"),
        ("median_ingroup_tip_bl", "Med Ingroup BL"),
        ("mean_sh_alrt", "SH-aLRT %"),
        ("mean_ufboot", "UFBoot %"),
        ("pct_dual_strong", "Dual-Strong %"),
    ])

    t_sup = df_to_html_table(sup, [
        ("gene", "Gene"),
        ("pdb_id", "wwPDB"),
        ("best_chain", "Chain"),
        ("mapping_method", "Mapping"),
        ("n_aligned_ca", "Aligned Cα"),
        ("seq_identity_pct", "ID %"),
        ("kabsch_rmsd_A", "RMSD (Å)"),
        ("n_residues_within_6A", "Non-Self ≤6 Å"),
        ("n_residues_direct_within_6A", "Direct ≤6 Å"),
    ])

    t_traps = df_to_html_table(traps, [
        ("gene", "Gene"),
        ("protein_len", "Length"),
        ("pct_idr_res", "IDR %"),
        ("idr_res_with_naive_contacts_ge4", "IDR False Cβ≥4"),
        ("blb_idr_false_contacts_ge4", "B/LB IDR False"),
        ("plp_within_6A_pct", "P/LP ≤6 Å %"),
        ("blb_within_6A_pct", "B/LB ≤6 Å %"),
    ])

    hs_view = holo_strat[holo_strat["analysis"].isin(["per_gene_fisher", "pooled_unstratified", "cmh_stratified_by_gene", "residue_collapsed_cmh"])]
    t_holo = df_to_html_table(hs_view, [
        ("scope", "Scope / Test"),
        ("plp_le6", "P/LP ≤6 Å"),
        ("plp_pct_le6", "P/LP %"),
        ("blb_le6", "B/LB ≤6 Å"),
        ("blb_pct_le6", "B/LB %"),
        ("odds_ratio", "OR"),
        ("ci_lo", "CI Low"),
        ("ci_hi", "CI High"),
        ("p_value", "p-value"),
        ("homogeneity_p", "BD Homog. p"),
    ])

    t_bm = df_to_html_table(bm, [
        ("model", "Model"),
        ("n_eval", "n"),
        ("auroc", "AUROC"),
        ("auroc_ci_lo", "Var CI Lo"),
        ("auroc_ci_hi", "Var CI Hi"),
        ("gene_ci_lo", "Gene CI Lo"),
        ("gene_ci_hi", "Gene CI Hi"),
        ("macro_gene_auroc", "Macro AUROC"),
        ("brier_score", "Brier"),
    ])

    t_pw = df_to_html_table(pw, [
        ("comparison", "Comparison"),
        ("hypothesis", "Hypothesis"),
        ("delta_auroc", "ΔAUROC"),
        ("ci_lo", "CI Low"),
        ("ci_hi", "CI High"),
        ("paired_bootstrap_p", "Bootstrap p"),
        ("p_floor_note", "Two-Sided Floor"),
    ])

    t_cal = df_to_html_table(cal[cal["scope"] == "POOLED"], [
        ("model_variant", "Variant"),
        ("n_eval", "n"),
        ("obs_prevalence", "Prevalence"),
        ("mean_pred", "Mean Pred"),
        ("brier_score", "Brier"),
        ("ece_10bin", "ECE (10-bin)"),
        ("cal_slope", "Slope"),
        ("cal_intercept", "Intercept"),
    ])

    t_lr = df_to_html_table(lr_df, [
        ("model", "Model"),
        ("score_band", "Score Band"),
        ("n_variants", "n"),
        ("n_plp", "P/LP"),
        ("n_blb", "B/LB"),
        ("obs_plp_frac", "Obs P/LP"),
        ("empirical_lr", "Empirical LR"),
        ("svi_lr_band", "SVI-Inspired Band"),
    ])

    ext_section = ""
    if ext_path.exists():
        edf = pd.read_csv(ext_path)
        t_ext = df_to_html_table(edf[edf["model"].isin(["M1_Biochem", "M3_Clean_Phylo", "M5_Gated_Phylo_Holo3D", "M6_AlphaMissense_Ref"])], [
            ("scope", "Scope"),
            ("model", "Model"),
            ("n_eval", "n"),
            ("n_plp", "P/LP"),
            ("n_blb", "B/LB"),
            ("auroc", "AUROC"),
            ("auroc_ci_lo", "CI Low"),
            ("auroc_ci_hi", "CI High"),
            ("brier_score", "Brier"),
            ("ece_10bin", "ECE"),
        ])
        ext_sup_html = ""
        if ext_sup_path.exists():
            esup = pd.read_csv(ext_sup_path)
            ext_sup_html = df_to_html_table(esup, [
                ("gene", "Gene"),
                ("pdb_id", "wwPDB"),
                ("best_chain", "Chain"),
                ("mapping_method", "Mapping"),
                ("n_aligned_ca", "Aligned Cα"),
                ("seq_identity_pct", "ID %"),
                ("kabsch_rmsd_A", "RMSD (Å)"),
                ("n_residues_within_6A", "Non-Self ≤6 Å"),
            ])
        ext_section = f"""
<h2 id="sec-ext">5. Independent External Validation (VHL + MLH1)</h2>
<p>The frozen 5-gene models were evaluated zero-shot on <b>{km['external_n_eval']:,}</b> unambiguous ClinVar variants in two untouched genes (<code>VHL</code> and <code>MLH1</code>) that were never used in training, feature selection, or calibration.</p>
{ext_sup_html}
{t_ext}
"""

    # Show ALL 25 rows (5 top candidates x 5 genes) — fixes old head(15) bug that dropped PTEN and TP53!
    t_top = df_to_html_table(top_vus, [
        ("gene", "Gene"),
        ("protein_variant", "Variant"),
        ("shannon_entropy", "H"),
        ("ml_rate", "ML Rate"),
        ("plddt", "pLDDT"),
        ("d_direct_func_A", "d_direct (Å)"),
        ("d_partner_A", "d_partner (Å)"),
        ("d_func_source_pdb", "wwPDB"),
        ("research_priority_score", "Priority Score"),
        ("am_pathogenicity", "AM v6"),
        ("research_priority_tier", "Tier"),
        ("exploratory_evo_only_code", "Evo-Only (No Struct)"),
    ])

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>protein-vus-phylo-3d-mapper: v2.0 Research Analysis Report</title>
<style>
  *, *::before, *::after {{ box-sizing: border-box; }}
  html {{ scroll-behavior: smooth; }}
  body {{
    font-family: "Helvetica Neue", Helvetica, Arial, sans-serif;
    font-size: 16px;
    line-height: 1.58;
    color: #4f4f4f;
    background: #e7e7e7;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.8);
    margin: 0 auto;
    padding: 44px 22px 56px;
    max-width: 760px;
  }}
  a {{ color: #d5000d; text-decoration: none; }}
  a:hover {{ color: #c5000c; text-decoration: underline; }}
  h1, h2, h3 {{ color: #303030; font-weight: bold; line-height: 1.25; }}
  h1 {{ font-size: 30px; margin: 0 0 12px; }}
  h2 {{ font-size: 22px; margin: 34px 0 10px; scroll-margin-top: 18px; }}
  h3 {{ font-size: 17px; margin: 22px 0 8px; }}
  p {{ margin: 10px 0 16px; text-align: justify; text-justify: inter-word; }}
  b, strong {{ font-weight: bold; color: #303030; }}
  code {{
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, "Courier New", monospace;
    font-size: 0.92em;
    color: #222;
    background: transparent;
    border: none;
    padding: 0;
    text-shadow: none;
  }}
  .doc-title-block {{ text-align: center; margin-bottom: 26px; }}
  .doc-title-block h1 {{ text-align: center; margin-bottom: 14px; }}
  .doc-author {{ font-size: 15px; color: #303030; margin: 4px 0; }}
  .doc-affiliation {{ font-size: 14px; color: #555; margin: 2px 0; }}
  .doc-date {{ font-size: 14px; color: #555; margin: 12px 0 0; }}
  .print-link {{
    margin-left: 10px; cursor: pointer; background: none; border: none;
    padding: 0; font: inherit; color: #d5000d; text-shadow: none;
  }}
  .print-link:hover {{ color: #c5000c; text-decoration: underline; }}
  .toc {{ margin: 18px 0 28px; }}
  .toc-links {{ line-height: 1.7; font-size: 15px; }}
  .alert {{
    padding: 12px 16px; margin: 18px 0 22px;
    text-shadow: 0 1px 0 rgba(255, 255, 255, 0.5);
    border: 1px solid #bababa; border-radius: 4px;
    color: #444; background-color: #f8f8f8;
    font-size: 15px; line-height: 1.55; text-align: justify; text-justify: inter-word;
  }}
  .table-wrap {{ width: 100%; overflow-x: auto; margin: 12px 0 22px; }}
  table {{
    width: 100%; border-collapse: collapse; border: 2px solid #d4d4d4;
    background: #f4f4f4; font-size: 12px; font-variant-numeric: tabular-nums; text-shadow: none;
  }}
  th, td {{ border: 2px solid #dcdcdc; padding: 5px 6px; text-align: center; color: #303030; vertical-align: middle; }}
  td.num {{ text-align: right; white-space: nowrap; }}
  th {{ font-weight: 700; background: #ebebeb; white-space: nowrap; }}
  tbody tr:hover td {{ background: #ffffff; }}
  table.summary-grid .val {{ font-size: 15px; font-weight: bold; }}
  figure {{ margin: 22px 0 26px; padding: 10px; background: #f8f8f8; border: 2px solid #d4d4d4; text-align: center; }}
  figure img {{ display: block; max-width: 100%; height: auto; margin: 0 auto; background: #ffffff; cursor: zoom-in; }}
  figcaption {{ font-size: 13.5px; color: #4f4f4f; margin-top: 8px; text-align: left; line-height: 1.48; }}
  footer {{ margin-top: 38px; padding-top: 16px; border-top: 1px solid #c6c6c6; font-size: 13px; color: #666; text-align: center; }}
  .lightbox {{
    position: fixed; inset: 0; z-index: 9999; display: none; align-items: center; justify-content: center;
    background: rgba(30, 30, 30, 0.88); padding: 20px; text-shadow: none;
  }}
  .lightbox.open {{ display: flex; }}
  .lightbox-inner {{
    max-width: 94vw; max-height: 92vh; background: #f8f8f8; border: 2px solid #bababa;
    border-radius: 4px; padding: 14px; display: flex; flex-direction: column; gap: 8px; position: relative;
  }}
  .lightbox-inner img {{ max-width: 100%; max-height: 76vh; object-fit: contain; background: #ffffff; cursor: zoom-out; }}
  .lightbox-caption {{ font-size: 13.5px; color: #303030; line-height: 1.45; }}
  .lightbox-close {{
    position: absolute; top: -13px; right: -13px; width: 30px; height: 30px; border-radius: 50%;
    border: 1px solid #999; background: #f8f8f8; color: #303030; font-size: 18px; line-height: 1; cursor: pointer;
  }}
  @media (max-width: 600px) {{
    body {{ padding: 24px 14px 40px; font-size: 15px; }}
    h1 {{ font-size: 24px; }}
    h2 {{ font-size: 19px; }}
    p, .alert {{ text-align: left; }}
  }}
  @media print {{
    body {{ background: #ffffff; color: #000000; text-shadow: none; max-width: none; padding: 0; font-size: 9.5pt; }}
    .print-link, .lightbox {{ display: none !important; }}
    figure, .alert, .table-wrap, tr {{ break-inside: avoid; }}
    h2, h3 {{ break-after: avoid; }}
    a {{ color: #000000; text-decoration: none; }}
  }}
</style>
</head>
<body>

<div class="doc-title-block">
  <h1>Protein VUS Phylogenetic and 3D Structural Mapper (v2.0)</h1>
  <p class="doc-author"><b>Mojtaba Rahmati</b> (<a href="mailto:mojtaba.rahmati.2001@gmail.com">mojtaba.rahmati.2001@gmail.com</a>)</p>
  <p class="doc-affiliation">Primary: <code>TP53</code>, <code>PTEN</code>, <code>BRCA1</code>, <code>GRIN2B</code>, <code>MSH2</code> &middot; External Validation: <code>VHL</code>, <code>MLH1</code></p>
  <p class="doc-date">Research Use Only &middot; Reproducible VUS Prioritization Report &middot; <button type="button" class="print-link" onclick="window.print()">Print / Save PDF</button></p>
</div>

<div class="alert">
  <b>Research Use Only (Non-Clinical).</b> This report separates <b>Predicted Molecular Impact</b>, <b>Non-Self Structural Context</b>, and <b>Research Priority</b> from clinical variant classification. It eliminates ACMG double-counting by removing <code>PM1</code> point stacking on top of <code>M5</code> and reports evolutionary-only exploratory scores (<code>M3</code>) separately. External population frequency (<code>gnomAD v4.1</code>), splicing (<code>SpliceAI</code>), segregation, and orthogonal functional assays remain mandatory before any clinical interpretation.
</div>

<p>
<b>Summary.</b> This report maps <b>{km['total_canonical_missense']:,}</b> canonical ClinVar missense SNVs across <code>TP53</code>, <code>PTEN</code>, <code>BRCA1</code>, <code>GRIN2B</code>, and <code>MSH2</code> with <b>{km['total_af_hg38_concordance_pct']:.2f}%</b> concordance against <code>AlphaFold hg38</code>. Under strict <code>K=5</code> Leave-One-Gene-Out evaluation (<code>n = {km['benchmark_n_total']:,}</code>; {km['benchmark_n_plp']:,} P/LP vs. {km['benchmark_n_blb']:,} B/LB), the gated phylogenetic and holo-structure model (<code>M5</code>) achieves pooled AUROC <b>{km['logo_auroc_M5_Gated_Phylo_Holo3D']:.4f}</b> (variant CI <code>{km['logo_auroc_M5_var_ci_lo']:.4f}–{km['logo_auroc_M5_var_ci_hi']:.4f}</code>; gene-cluster CI <code>{km['logo_auroc_M5_gene_ci_lo']:.4f}–{km['logo_auroc_M5_gene_ci_hi']:.4f}</code>), with nested Platt Brier <b>{km['m5_brier_platt']:.4f}</b> and ECE <b>{km['m5_ece_platt']:.4f}</b>. On the untouched external validation cohort (<code>VHL</code> + <code>MLH1</code>, <code>n = {km['external_n_eval']:,}</code>), frozen <code>M5</code> achieves AUROC <b>{km['external_auroc_M5']:.4f}</b>. Across <b>{km['n_vus_total']:,}</b> real ClinVar missense VUS scored strictly out-of-fold, <code>M5</code> correlates with <code>AlphaMissense v6</code> at Spearman ρ = <b>{km['vus_spearman_m5_vs_alphamissense']:.4f}</b>.
</p>

<div class="table-wrap">
  <table class="summary-grid" aria-label="Summary metrics">
    <thead>
      <tr>
        <th>Missense Mapped</th>
        <th>LOGO n</th>
        <th>M5 AUROC</th>
        <th>Platt Brier / ECE</th>
        <th>Ext AUROC (VHL+MLH1)</th>
        <th>VUS Triaged</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td class="val">{km['total_canonical_missense']:,}</td>
        <td class="val">{km['benchmark_n_total']:,}</td>
        <td class="val">{km['logo_auroc_M5_Gated_Phylo_Holo3D']:.4f}</td>
        <td class="val">{km['m5_brier_platt']:.4f} / {km['m5_ece_platt']:.4f}</td>
        <td class="val">{km['external_auroc_M5']:.4f}</td>
        <td class="val">{km['n_vus_total']:,}</td>
      </tr>
    </tbody>
  </table>
</div>

<div class="toc">
  <h2 id="table_of_contents">Table of contents</h2>
  <div class="toc-links">
    <a href="#sec-1">1. Coordinate forensics and orthology provenance</a><br>
    <a href="#sec-2">2. Phylogenetics: paralog contamination and LBA</a><br>
    <a href="#sec-3">3. Hardened mmCIF, AlphaFold gating, and CMH holo enrichment</a><br>
    <a href="#sec-4">4. Strict LOGO benchmark, calibration, and likelihood ratios</a><br>
    <a href="#sec-ext">5. Independent external validation (VHL + MLH1)</a><br>
    <a href="#sec-6">6. Zero-double-counting VUS research priority triage (all 5 genes)</a><br>
  </div>
</div>

<h2 id="sec-1">1. Coordinate forensics and orthology provenance</h2>
<p>Each ClinVar SNV was translated on the canonical <code>MANE Select</code> strand, cross-checked against UniProt and AlphaFold DB, and verified against <code>AF-*-F1-hg38.csv</code>. Ortholog sequences were audited for <code>Swiss-Prot</code> vs. <code>TrEMBL</code> provenance, optional <code>Ensembl Compara</code> confirmation, and a local <code>BLOSUM62</code> paralog-margin guard.</p>
{t_ch1}
{t_orth}

<h2 id="sec-2">2. Phylogenetics: paralog contamination (H1) and LBA / over-trimming (H2)</h2>
<figure>
  <img src="figures/fig1_phylo_lba_paralog_audit.png" alt="Figure 1: Phylogenetic LBA and Paralog Audit">
  <figcaption><b>Figure 1.</b> MAFFT L-INS-i and IQ-TREE v2.4.0 audit on the <code>TP53/TP63/TP73</code> family (Panels A-B, corrected terminal tip counts) and site Shannon entropy shifts after adding human out-paralogs across all 5 primary genes (Panels C-D). <a href="figures/fig1_phylo_lba_paralog_audit.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_par}
{t_lba}

<h2 id="sec-3">3. Hardened mmCIF, AlphaFold gating, and CMH holo enrichment (H3)</h2>
<p>The mmCIF parser handles insertion codes, occupancy-based alternate conformers, and modified polymer amino acids (rescuing <code>SEP</code> in <code>1T29</code> and <code>HYP</code> in <code>1LM8</code>). Self-chain motif ranges are stored as boolean annotations only, removing the covalent peptide-bond 1.33 Å artifact. Holo enrichment is stratified by gene using Cochran–Mantel–Haenszel (CMH) and Breslow–Day homogeneity testing.</p>
<figure>
  <img src="figures/fig2_alphafold_pae_vs_wwpdb_traps.png" alt="Figure 2: AlphaFold PAE vs wwPDB Traps">
  <figcaption><b>Figure 2.</b> BRCA1 PAE matrix showing false IDR contacts (Panel A), GRIN2B transmembrane/pore topology (Panel B), Kabsch SVD Cα RMSD across 6 primary wwPDB complexes (Panel C), and non-self holo enrichment with per-gene Fisher OR and CMH stratified test (Panel D). <a href="figures/fig2_alphafold_pae_vs_wwpdb_traps.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_sup}
{t_traps}
{t_holo}

<h2 id="sec-4">4. Strict LOGO benchmark, calibration, and likelihood ratios</h2>
<figure>
  <img src="figures/fig3_logo_benchmark_and_ablation.png" alt="Figure 3: LOGO Benchmark and Calibration">
  <figcaption><b>Figure 3.</b> Out-of-fold ROC curves (Panel A), nested Platt calibration reliability diagram (Panel B), per-gene LOGO and untouched external validation AUROC heatmap (Panel C), and dual-level uncertainty ablation showing both variant-level and K=5 gene-cluster 95% CIs (Panel D). <a href="figures/fig3_logo_benchmark_and_ablation.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_bm}
{t_pw}
<h3>Calibration summary (nested OOF)</h3>
{t_cal}
<h3>Empirical likelihood ratios across score bands</h3>
{t_lr}

{ext_section}

<h2 id="sec-6">6. Zero-double-counting VUS research priority triage (all 5 genes)</h2>
<p>Every VUS in gene <code>G</code> is scored strictly out-of-fold using the LOGO model trained without gene <code>G</code>. Below are the top 5 candidates per gene (25 total across <code>BRCA1</code>, <code>GRIN2B</code>, <code>MSH2</code>, <code>PTEN</code>, and <code>TP53</code>). Structural context is reported separately without stacking <code>PM1</code> points onto <code>M5</code>.</p>
<figure>
  <img src="figures/fig4_clinical_vus_3d_phylo_triage.png" alt="Figure 4: Research Priority Triage">
  <figcaption><b>Figure 4.</b> 2D evolutionary and structural prioritization landscape across {km['n_vus_total']:,} real ClinVar missense VUS (Panel A), alongside per-gene research tier composition and Spearman concordance with AlphaMissense v6 (Panel B). <a href="figures/fig4_clinical_vus_3d_phylo_triage.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_top}

<footer>
  Generated by <code>src/06_build_report.py</code> &middot; Research Use Only &middot; 300 DPI PNG + vector SVG<br>
  <a href="https://github.com/Mojtaba20011/protein-vus-phylo-3d-mapper">Source repository</a>
</footer>

<div id="lightbox" class="lightbox" role="dialog" aria-modal="true" aria-label="Enlarged figure preview">
  <div class="lightbox-inner">
    <button type="button" class="lightbox-close" id="lightbox-close" aria-label="Close preview">&times;</button>
    <img id="lightbox-img" src="" alt="">
    <div id="lightbox-caption" class="lightbox-caption"></div>
  </div>
</div>

<script>
  (function () {{
    const lb = document.getElementById("lightbox");
    const lbImg = document.getElementById("lightbox-img");
    const lbCap = document.getElementById("lightbox-caption");
    const closeBtn = document.getElementById("lightbox-close");
    function close() {{ lb.classList.remove("open"); lbImg.src = ""; }}
    document.querySelectorAll("figure img").forEach((img) => {{
      img.addEventListener("click", () => {{
        lbImg.src = img.src;
        lbImg.alt = img.alt;
        const fig = img.closest("figure");
        const cap = fig ? fig.querySelector("figcaption") : null;
        lbCap.innerHTML = cap ? cap.innerHTML : "";
        lb.classList.add("open");
      }});
    }});
    lb.addEventListener("click", (e) => {{ if (e.target === lb || e.target === lbImg) close(); }});
    closeBtn.addEventListener("click", close);
    document.addEventListener("keydown", (e) => {{ if (e.key === "Escape") close(); }});
  }})();
</script>
</body>
</html>
"""
    REPORT_PATH.write_text(doc, encoding="utf-8")
    print(f"[DONE] Saved standalone HTML report: {REPORT_PATH} ({REPORT_PATH.stat().st_size/1024:.1f} KB)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
