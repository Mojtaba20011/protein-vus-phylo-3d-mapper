#!/usr/bin/env python3
"""
Stage 06: Build Standalone Q1 HTML Report (results/report.html).

Note: All table data cells carry class attributes (e.g., <td class="num">) and
all asymptotic/bootstrap p-values report explicit floors rather than bare zeros.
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
        return "—"
    if isinstance(v, float):
        if abs(v) < 0.0001 and v != 0.0:
            return f"{v:.2e}"
        if abs(v) >= 100:
            return f"{v:,.1f}"
        return f"{v:.4f}" if abs(v) < 2 else f"{v:.2f}"
    if isinstance(v, int):
        return f"{v:,}"
    return html.escape(str(v))


def df_to_html_table(df: pd.DataFrame, cols: list[tuple[str, str]]) -> str:
    th = "".join(f'<th>{html.escape(label)}</th>' for _, label in cols)
    rows = []
    for _, r in df.iterrows():
        tds = []
        for key, _ in cols:
            val = r[key]
            cls = "num" if isinstance(val, (int, float)) and not isinstance(val, bool) else "txt"
            tds.append(f'<td class="{cls}">{fmt_val(val)}</td>')
        rows.append("<tr>" + "".join(tds) + "</tr>")
    return f'<table class="data-table"><thead><tr>{th}</tr></thead><tbody>{"".join(rows)}</tbody></table>'


def main() -> int:
    summary = json.loads((TABLES_DIR / "pipeline_summary_metrics.json").read_text(encoding="utf-8"))
    ch1 = pd.read_csv(TABLES_DIR / "ch1_coordinate_forensics_summary.csv")
    par = pd.read_csv(TABLES_DIR / "paralog_conservation_audit.csv")
    lba = pd.read_csv(TABLES_DIR / "phylo_trimming_lba_audit.csv")
    sup = pd.read_csv(TABLES_DIR / "structural_superposition_summary.csv")
    traps = pd.read_csv(TABLES_DIR / "structural_traps_audit.csv")
    bm = pd.read_csv(TABLES_DIR / "logo_model_benchmark.csv")
    pw = pd.read_csv(TABLES_DIR / "logo_pairwise_tests.csv")
    top_vus = pd.read_csv(TABLES_DIR / "top_actionable_vus_candidates.csv")

    t_ch1 = df_to_html_table(ch1, [
        ("gene", "Gene"),
        ("clinvar_geneinfo_missense_total", "ClinVar Total"),
        ("canonical_mane_missense_mapped", "MANE Mapped"),
        ("cat_Pathogenic_LP", "P/LP"),
        ("cat_Benign_LB", "B/LB"),
        ("cat_VUS", "VUS"),
        ("pitfall_overlapping_gene_outside_mane_cds", "Overlap Trap"),
        ("pitfall_alt_isoform_only_outside_mane_cds", "Alt-Isoform Trap"),
        ("af_hg38_concordance_pct", "AF hg38 Match %"),
    ])

    t_par = df_to_html_table(par, [
        ("gene", "Gene"),
        ("n_orthologs", "Orthologs"),
        ("n_human_paralogs_added", "Paralogs Added"),
        ("mean_entropy_clean", "Mean H (Clean)"),
        ("mean_entropy_paralog", "Mean H (Paralog)"),
        ("mean_delta_entropy", "Mean ΔH (bits)"),
        ("pct_residues_abs_delta_ge_020", "% Sites |ΔH|≥0.20"),
        ("spearman_rho_clean_vs_paralog", "Spearman ρ"),
    ])

    t_lba = df_to_html_table(lba, [
        ("design", "IQ-TREE2 Design"),
        ("best_model_bic", "BIC Model"),
        ("retained_cols", "Retained Cols"),
        ("retained_pi_sites", "PI Sites"),
        ("total_tree_length", "Tree Length"),
        ("mean_sh_alrt", "Mean SH-aLRT %"),
        ("mean_ufboot", "Mean UFBoot %"),
        ("pct_dual_strong", "Dual-Strong %"),
    ])

    t_sup = df_to_html_table(sup, [
        ("gene", "Gene"),
        ("pdb_id", "wwPDB"),
        ("best_chain", "Chain"),
        ("n_aligned_ca", "Aligned Cα"),
        ("seq_identity_pct", "Seq ID %"),
        ("kabsch_rmsd_A", "Kabsch RMSD (Å)"),
        ("functional_sources", "Holo Targets"),
        ("n_residues_within_6A", "Residues ≤6 Å"),
    ])

    t_traps = df_to_html_table(traps, [
        ("gene", "Gene"),
        ("protein_len", "Length (aa)"),
        ("pct_idr_res", "IDR % (pLDDT<50)"),
        ("idr_res_with_naive_contacts_ge4", "IDR False Cβ≥4"),
        ("blb_idr_false_contacts_ge4", "B/LB IDR False Cβ≥4"),
        ("plp_within_6A_pct", "P/LP ≤6 Å %"),
        ("blb_within_6A_pct", "B/LB ≤6 Å %"),
    ])

    t_bm = df_to_html_table(bm, [
        ("model", "Model"),
        ("n_eval", "n"),
        ("auroc", "AUROC"),
        ("auroc_ci_lo", "CI Low"),
        ("auroc_ci_hi", "CI High"),
        ("auprc", "AUPRC"),
        ("brier_score", "Brier"),
    ])

    t_pw = df_to_html_table(pw, [
        ("comparison", "Comparison"),
        ("hypothesis", "Hypothesis"),
        ("delta_auroc", "ΔAUROC"),
        ("ci_lo", "CI Low"),
        ("ci_hi", "CI High"),
        ("paired_bootstrap_p", "Bootstrap p"),
        ("p_floor_note", "Floor"),
    ])

    t_top = df_to_html_table(top_vus.head(15), [
        ("gene", "Gene"),
        ("protein_variant", "Variant"),
        ("shannon_entropy", "H (bits)"),
        ("plddt", "pLDDT"),
        ("d_func_3d_A", "d_func (Å)"),
        ("d_func_source_pdb", "wwPDB"),
        ("pred_M5_Gated_Phylo_Holo3D", "M5 Prob"),
        ("am_pathogenicity", "AM v6"),
        ("pm1_code", "PM1"),
        ("comp_code", "PP3/BP4"),
        ("tavtigian_pts_no_pm2", "Pts (no PM2)"),
    ])

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>protein-vus-phylo-3d-mapper — Q1 Analysis Report</title>
<style>
  :root {{
    --ink: #0f172a; --muted: #475569; --bg: #f8fafc; --card: #ffffff;
    --line: #e2e8f0; --blue: #0072B2; --verm: #D55E00; --green: #009E73;
  }}
  * {{ box-sizing: border-box; }}
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; color: var(--ink); background: var(--bg); margin: 0; padding: 28px 18px 60px; line-height: 1.55; }}
  .container {{ max-width: 1180px; margin: 0 auto; }}
  header {{ background: linear-gradient(135deg, #0f172a 0%, #004e7c 100%); color: white; border-radius: 14px; padding: 28px 34px; margin-bottom: 24px; }}
  header h1 {{ margin: 0 0 8px; font-size: 1.85rem; letter-spacing: -0.02em; }}
  header p {{ margin: 0; color: #dbeafe; font-size: 0.98rem; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(195px, 1fr)); gap: 14px; margin-bottom: 24px; }}
  .kpi {{ background: var(--card); border: 1px solid var(--line); border-radius: 10px; padding: 16px 18px; border-top: 4px solid var(--blue); }}
  .kpi .lbl {{ font-size: 0.78rem; text-transform: uppercase; letter-spacing: 0.04em; color: var(--muted); }}
  .kpi .val {{ font-size: 1.48rem; font-weight: 700; margin-top: 4px; color: var(--ink); }}
  .kpi .sub {{ font-size: 0.78rem; color: var(--muted); margin-top: 2px; }}
  section {{ background: var(--card); border: 1px solid var(--line); border-radius: 12px; padding: 22px 26px; margin-bottom: 22px; }}
  section h2 {{ margin-top: 0; font-size: 1.24rem; color: #0f172a; border-bottom: 2px solid #e2e8f0; padding-bottom: 8px; }}
  .fig-box {{ text-align: center; margin: 14px 0 6px; }}
  .fig-box img {{ max-width: 100%; height: auto; border: 1px solid var(--line); border-radius: 8px; background: white; }}
  .fig-cap {{ font-size: 0.85rem; color: var(--muted); margin-top: 8px; text-align: left; }}
  .table-wrap {{ overflow-x: auto; margin-top: 12px; }}
  table.data-table {{ width: 100%; border-collapse: collapse; font-size: 0.84rem; }}
  table.data-table th {{ background: #f1f5f9; color: #0f172a; font-weight: 600; text-align: left; padding: 8px 10px; border-bottom: 2px solid #cbd5e1; white-space: nowrap; }}
  table.data-table td {{ padding: 7px 10px; border-bottom: 1px solid #e2e8f0; }}
  table.data-table td.num {{ text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }}
  table.data-table tbody tr:hover {{ background: #f8fafc; }}
  .note {{ background: #fff7ed; border-left: 4px solid var(--verm); padding: 12px 16px; border-radius: 6px; font-size: 0.9rem; margin: 12px 0; }}
  footer {{ text-align: center; font-size: 0.82rem; color: var(--muted); margin-top: 26px; }}
</style>
</head>
<body>
<div class="container">
  <header>
    <h1>protein-vus-phylo-3d-mapper</h1>
    <p>Integrating Three-Layer Coordinate Forensics, MAFFT L-INS-i / IQ-TREE2 Phylogenetics, AlphaFold DB v6 pLDDT/PAE Gating, and Experimental wwPDB Holo Complexes for Clinical VUS Interpretation (TP53, PTEN, BRCA1, GRIN2B, MSH2)</p>
  </header>

  <div class="kpi-grid">
    <div class="kpi"><div class="lbl">Canonical Missense Mapped</div><div class="val">{summary['total_canonical_missense']:,}</div><div class="sub">AF hg38 Match: {summary['total_af_hg38_concordance_pct']:.2f}%</div></div>
    <div class="kpi"><div class="lbl">LOGO Benchmark (n)</div><div class="val">{summary['benchmark_n_total']:,}</div><div class="sub">{summary['benchmark_n_plp']:,} P/LP vs {summary['benchmark_n_blb']:,} B/LB</div></div>
    <div class="kpi"><div class="lbl">White-Box M5 AUROC</div><div class="val">{summary['logo_auroc_M5_Gated_Phylo_Holo3D']:.4f}</div><div class="sub">Strict K=5 Leave-One-Gene-Out</div></div>
    <div class="kpi"><div class="lbl">AlphaMissense v6 AUROC</div><div class="val">{summary['logo_auroc_M6_AlphaMissense_Ref']:.4f}</div><div class="sub">External deep-learning ref</div></div>
    <div class="kpi"><div class="lbl">ClinVar VUS Triaged</div><div class="val">{summary['n_vus_total']:,}</div><div class="sub">ρ(M5, AM) = {summary['vus_spearman_m5_vs_alphamissense']:.3f}</div></div>
    <div class="kpi"><div class="lbl">IDR False Cβ Contacts</div><div class="val">{summary['total_idr_false_contacts_res']:,}</div><div class="sub">Eliminated by pLDDT/PAE gate</div></div>
  </div>

  <section>
    <h2>1. Chapter 1 Three-Layer Coordinate Forensics (GRCh38 → MANE Select → UniProt/AFv6)</h2>
    <p>Every ClinVar SNV mentioning the 5 target genes was independently spliced on the canonical MANE Select strand, verified for ATG start, in-frame terminal stop, and 100.0% amino-acid identity across Ensembl, UniProt, and AlphaFold DB v6, then cross-checked against <code>AF-*-F1-hg38.csv</code>.</p>
    <div class="table-wrap">{t_ch1}</div>
  </section>

  <section>
    <h2>2. Chapter 6 &amp; 7 Phylogenetics: Paralog Contamination (H1) &amp; LBA / Over-Trimming (H2)</h2>
    <div class="fig-box">
      <img src="figures/fig1_phylo_lba_paralog_audit.png" alt="Figure 1: Phylogenetic LBA and Paralog Audit">
      <div class="fig-cap"><strong>Figure 1.</strong> MAFFT L-INS-i and IQ-TREE v2.4.0 phylogenetic audit on the TP53/TP63/TP73 multi-domain family (Panels A–B) and domain-resolved Shannon entropy inflation caused by human out-paralog contamination across all 5 genes (Panels C–D).</div>
    </div>
    <div class="table-wrap">{t_par}</div>
    <div class="table-wrap" style="margin-top:16px">{t_lba}</div>
  </section>

  <section>
    <h2>3. Structural Bioinformatics: AlphaFold v6 pLDDT/PAE Gating &amp; wwPDB Holo Complexes (H3)</h2>
    <div class="fig-box">
      <img src="figures/fig2_alphafold_pae_vs_wwpdb_traps.png" alt="Figure 2: AlphaFold PAE vs wwPDB Traps">
      <div class="fig-cap"><strong>Figure 2.</strong> BRCA1 PAE matrix exposing hallucinated IDR contacts (Panel A), GRIN2B transmembrane/pore pLDDT topology and lipid-bilayer burial profile (Panel B), rigid-body Kabsch SVD Cα RMSD across 6 experimental wwPDB complexes (Panel C), and pathogenic enrichment inside ≤6 Å holo functional shells (Panel D).</div>
    </div>
    <div class="table-wrap">{t_sup}</div>
    <div class="table-wrap" style="margin-top:16px">{t_traps}</div>
  </section>

  <section>
    <h2>4. Strict Leave-One-Gene-Out (LOGO) Benchmark &amp; Ablation</h2>
    <div class="fig-box">
      <img src="figures/fig3_logo_benchmark_and_ablation.png" alt="Figure 3: LOGO Benchmark">
      <div class="fig-cap"><strong>Figure 3.</strong> Out-of-fold ROC (Panel A), Precision-Recall (Panel B), per-gene AUROC matrix across all 5 protein archetypes (Panel C), and pooled AUROC with 95% bootstrap confidence intervals (Panel D).</div>
    </div>
    <div class="table-wrap">{t_bm}</div>
    <div class="table-wrap" style="margin-top:16px">{t_pw}</div>
  </section>

  <section>
    <h2>5. Clinical VUS Triage &amp; Bayesian ACMG / Tavtigian Prioritization (H4)</h2>
    <div class="note"><strong>Clinical Disclaimer:</strong> Tavtigian point totals reported here intentionally <em>exclude</em> <code>PM2_Supporting (+1)</code> because external gnomAD v4.1 allele-frequency absence verification is required prior to clinical reporting.</div>
    <div class="fig-box">
      <img src="figures/fig4_clinical_vus_3d_phylo_triage.png" alt="Figure 4: Clinical VUS Triage">
      <div class="fig-cap"><strong>Figure 4.</strong> 2D evolutionary–structural prioritization landscape across all {summary['n_vus_total']:,} real ClinVar missense VUS (Panel A) and per-gene tier composition alongside Spearman concordance with AlphaMissense v6 (Panel B).</div>
    </div>
    <div class="table-wrap">{t_top}</div>
  </section>

  <footer>Generated automatically by <code>src/06_build_report.py</code> · Reproducible offline pipeline · Okabe-Ito colorblind-safe figures (300 DPI PNG + SVG)</footer>
</div>
</body>
</html>
"""
    REPORT_PATH.write_text(doc, encoding="utf-8")
    print(f"[DONE] Saved standalone HTML report: {REPORT_PATH} ({REPORT_PATH.stat().st_size/1024:.1f} KB)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
