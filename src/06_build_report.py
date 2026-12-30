#!/usr/bin/env python3
"""
Stage 06: Build Standalone HTML Report (results/report.html) in DocOnce Tactile Black style.
All table data cells carry class attributes and asymptotic/bootstrap p-values report explicit floors.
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
    return f'<div class="table-wrap"><table class="data-table"><thead><tr>{th}</tr></thead><tbody>{"".join(rows)}</tbody></table></div>'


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
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>protein-vus-phylo-3d-mapper: Analysis Report</title>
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
    background: #f4f4f4; font-size: 12.5px; font-variant-numeric: tabular-nums; text-shadow: none;
  }}
  th, td {{ border: 2px solid #dcdcdc; padding: 6px 7px; text-align: center; color: #303030; vertical-align: middle; }}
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
  <h1>Protein VUS Phylogenetic and 3D Structural Mapper</h1>
  <p class="doc-author"><b>Mojtaba Rahmati</b> (<a href="mailto:mojtaba.rahmati.2001@gmail.com">mojtaba.rahmati.2001@gmail.com</a>)</p>
  <p class="doc-affiliation">Genes: <code>TP53</code>, <code>PTEN</code>, <code>BRCA1</code>, <code>GRIN2B</code>, <code>MSH2</code> &middot; <code>MAFFT L-INS-i</code> / <code>IQ-TREE2</code> / <code>AlphaFold v6</code> / <code>wwPDB</code></p>
  <p class="doc-date">Reproducible VUS Triage Report &middot; <button type="button" class="print-link" onclick="window.print()">Print / Save PDF</button></p>
</div>

<p>
<b>Summary.</b> This report maps <b>{summary['total_canonical_missense']:,}</b> canonical ClinVar missense SNVs across <code>TP53</code>, <code>PTEN</code>, <code>BRCA1</code>, <code>GRIN2B</code>, and <code>MSH2</code> with <b>{summary['total_af_hg38_concordance_pct']:.2f}%</b> concordance against <code>AlphaFold hg38</code>. Under strict <code>K=5</code> Leave-One-Gene-Out evaluation (<code>n = {summary['benchmark_n_total']:,}</code>; {summary['benchmark_n_plp']:,} P/LP vs. {summary['benchmark_n_blb']:,} B/LB), the gated phylogenetic and holo-structure model (<code>M5</code>) achieves AUROC <b>{summary['logo_auroc_M5_Gated_Phylo_Holo3D']:.4f}</b>, compared with <b>{summary['logo_auroc_M6_AlphaMissense_Ref']:.4f}</b> for <code>AlphaMissense v6</code>. Across <b>{summary['n_vus_total']:,}</b> real ClinVar missense VUS, <code>M5</code> correlates with <code>AlphaMissense v6</code> at Spearman ρ = <b>{summary['vus_spearman_m5_vs_alphamissense']:.3f}</b>.
</p>

<div class="table-wrap">
  <table class="summary-grid" aria-label="Summary metrics">
    <thead>
      <tr>
        <th>Missense Mapped</th>
        <th>LOGO n</th>
        <th>M5 AUROC</th>
        <th>AlphaMissense v6</th>
        <th>VUS Triaged</th>
        <th>IDR Traps Cut</th>
      </tr>
    </thead>
    <tbody>
      <tr>
        <td class="val">{summary['total_canonical_missense']:,}</td>
        <td class="val">{summary['benchmark_n_total']:,}</td>
        <td class="val">{summary['logo_auroc_M5_Gated_Phylo_Holo3D']:.4f}</td>
        <td class="val">{summary['logo_auroc_M6_AlphaMissense_Ref']:.4f}</td>
        <td class="val">{summary['n_vus_total']:,}</td>
        <td class="val">{summary['total_idr_false_contacts_res']:,}</td>
      </tr>
    </tbody>
  </table>
</div>

<div class="toc">
  <h2 id="table_of_contents">Table of contents</h2>
  <div class="toc-links">
    <a href="#sec-1">1. Three-layer coordinate forensics</a><br>
    <a href="#sec-2">2. Phylogenetics: paralog contamination and LBA</a><br>
    <a href="#sec-3">3. AlphaFold v6 gating and wwPDB holo complexes</a><br>
    <a href="#sec-4">4. Strict Leave-One-Gene-Out benchmark</a><br>
    <a href="#sec-5">5. Clinical VUS triage (Bayesian Tavtigian ACMG)</a><br>
  </div>
</div>

<h2 id="sec-1">1. Three-layer coordinate forensics</h2>
<p>Each ClinVar SNV mentioning the 5 target genes was spliced on the canonical <code>MANE Select</code> strand, checked for an ATG start codon, in-frame terminal stop, and 100.0% amino-acid identity across Ensembl, UniProt, and AlphaFold DB v6, then verified against <code>AF-*-F1-hg38.csv</code>.</p>
{t_ch1}

<h2 id="sec-2">2. Phylogenetics: paralog contamination (H1) and LBA / over-trimming (H2)</h2>
<figure>
  <img src="figures/fig1_phylo_lba_paralog_audit.png" alt="Figure 1: Phylogenetic LBA and Paralog Audit">
  <figcaption><b>Figure 1.</b> MAFFT L-INS-i and IQ-TREE v2.4.0 audit on the <code>TP53/TP63/TP73</code> family (Panels A-B) and site Shannon entropy shifts after adding human out-paralogs across all 5 genes (Panels C-D). <a href="figures/fig1_phylo_lba_paralog_audit.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_par}
{t_lba}

<h2 id="sec-3">3. AlphaFold v6 gating and wwPDB holo complexes (H3)</h2>
<figure>
  <img src="figures/fig2_alphafold_pae_vs_wwpdb_traps.png" alt="Figure 2: AlphaFold PAE vs wwPDB Traps">
  <figcaption><b>Figure 2.</b> BRCA1 PAE matrix showing false IDR contacts (Panel A), GRIN2B transmembrane/pore pLDDT topology and burial profile (Panel B), rigid-body Kabsch SVD Cα RMSD across 6 experimental wwPDB complexes (Panel C), and pathogenic enrichment inside ≤6 Å holo functional shells (Panel D). <a href="figures/fig2_alphafold_pae_vs_wwpdb_traps.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_sup}
{t_traps}

<h2 id="sec-4">4. Strict Leave-One-Gene-Out benchmark</h2>
<figure>
  <img src="figures/fig3_logo_benchmark_and_ablation.png" alt="Figure 3: LOGO Benchmark">
  <figcaption><b>Figure 3.</b> Out-of-fold ROC (Panel A), Precision-Recall (Panel B), per-gene AUROC across all 5 archetypes (Panel C), and pooled AUROC with 95% bootstrap confidence intervals (Panel D). <a href="figures/fig3_logo_benchmark_and_ablation.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_bm}
{t_pw}

<h2 id="sec-5">5. Clinical VUS triage (Bayesian Tavtigian ACMG, H4)</h2>
<div class="alert">
  <b>Clinical disclaimer.</b> Tavtigian point totals here intentionally exclude <code>PM2_Supporting (+1)</code> because external <code>gnomAD v4.1</code> allele-frequency absence must be verified before clinical reporting.
</div>
<figure>
  <img src="figures/fig4_clinical_vus_3d_phylo_triage.png" alt="Figure 4: Clinical VUS Triage">
  <figcaption><b>Figure 4.</b> 2D evolutionary and structural prioritization landscape across {summary['n_vus_total']:,} real ClinVar missense VUS (Panel A), alongside per-gene tier composition and Spearman concordance with AlphaMissense v6 (Panel B). <a href="figures/fig4_clinical_vus_3d_phylo_triage.svg" target="_blank">[Vector SVG]</a></figcaption>
</figure>
{t_top}

<footer>
  Generated by <code>src/06_build_report.py</code> &middot; Offline reproducible pipeline &middot; 300 DPI PNG + vector SVG<br>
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
