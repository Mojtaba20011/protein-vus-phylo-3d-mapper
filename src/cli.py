#!/usr/bin/env python3
"""
General-purpose CLI for protein-vus-phylo-3d-mapper (Research Use Only).

Subcommands:
  - run-panel: Run the configured benchmark pipeline (Stage 01 -> 07).
  - score-variants: Annotate and prioritize a user CSV or VCF of missense variants
    with optional external gnomAD v4.1 AF/FAF95 TSV, SpliceAI delta TSV, and
    ChimeraX (.cxc) 3D visualization script export.

Example:
  python -m src.cli score-variants \
      --input tests/fixtures/demo_variants.csv \
      --output results/demo_triage \
      --gnomad-tsv tests/fixtures/demo_gnomad.tsv \
      --spliceai-tsv tests/fixtures/demo_spliceai.tsv \
      --chimerax
"""

from __future__ import annotations

import argparse
import hashlib
import html
import json
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
CONFIG_PATH = REPO_ROOT / "config" / "panel_config.json"

TIER_COLORS_CHIMERAX = {
    "Tier1_HighPriority_Assay": "#D55E00",
    "Tier2_Elevated_Molecular_Signal": "#E69F00",
    "Tier3_Indeterminate_VUS": "#94A3B8",
    "Tier4_Low_Molecular_Signal": "#0072B2",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_supported_genes() -> Dict[str, Dict[str, Any]]:
    cfg = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    out: Dict[str, Dict[str, Any]] = {}
    for item in cfg["primary_panel"]:
        out[str(item["gene"]).upper()] = item
    return out


def parse_input_variants(input_path: Path, supported: Dict[str, Dict[str, Any]]) -> pd.DataFrame:
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")
    suffix = input_path.suffix.lower()
    if suffix == ".csv":
        df = pd.read_csv(input_path)
    elif suffix in (".tsv", ".txt"):
        df = pd.read_csv(input_path, sep="\t")
    elif suffix == ".vcf":
        rows: List[Dict[str, Any]] = []
        with input_path.open("r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 8:
                    continue
                info = parts[7]
                kv = dict(tok.split("=", 1) for tok in info.split(";") if "=" in tok)
                gene = kv.get("GENE", "").upper()
                pvar = kv.get("PROTEIN_VARIANT", "")
                rows.append({"gene": gene, "protein_variant": pvar, "chrom": parts[0], "pos_grch38": parts[1]})
        df = pd.DataFrame(rows)
    else:
        raise ValueError(f"Unsupported input format '{suffix}'. Use .csv, .tsv, or .vcf.")

    if "gene" not in df.columns or "protein_variant" not in df.columns:
        raise ValueError("Input must contain 'gene' and 'protein_variant' columns (e.g., TP53,R175C).")

    df["gene"] = df["gene"].astype(str).str.upper().str.strip()
    df["protein_variant"] = df["protein_variant"].astype(str).str.strip()

    unsupported = sorted(set(df["gene"]) - set(supported.keys()))
    if unsupported:
        raise ValueError(
            f"Unsupported gene(s) for precomputed model triage: {unsupported}. "
            f"Supported genes: {sorted(supported.keys())}. Add new genes to config/panel_config.json and run Stage 01-04 first."
        )
    return df


def apply_optional_gnomad(merged: pd.DataFrame, gnomad_path: Path | None) -> pd.DataFrame:
    merged["gnomad_af"] = float("nan")
    merged["gnomad_faf95"] = float("nan")
    merged["gnomad_context_flag"] = "NOT_PROVIDED"
    if gnomad_path is None:
        return merged
    gdf = pd.read_csv(gnomad_path, sep="\t" if gnomad_path.suffix.lower() == ".tsv" else ",")
    gdf["gene"] = gdf["gene"].astype(str).str.upper().str.strip()
    gdf["protein_variant"] = gdf["protein_variant"].astype(str).str.strip()
    lookup = gdf.set_index(["gene", "protein_variant"])
    for idx, r in merged.iterrows():
        key = (r["gene"], r["protein_variant"])
        if key in lookup.index:
            rec = lookup.loc[key]
            if isinstance(rec, pd.DataFrame):
                rec = rec.iloc[0]
            af = float(rec.get("gnomad_af", float("nan")))
            faf = float(rec.get("gnomad_faf95", float("nan")))
            merged.at[idx, "gnomad_af"] = af
            merged.at[idx, "gnomad_faf95"] = faf
            if af >= 0.05:
                merged.at[idx, "gnomad_context_flag"] = "COMMON_AF_GE_5PCT"
            elif af >= 0.01:
                merged.at[idx, "gnomad_context_flag"] = "ELEVATED_AF_GE_1PCT"
            elif af == 0.0 or af < 1e-5:
                merged.at[idx, "gnomad_context_flag"] = "RARE_OR_ABSENT_PM2_CONTEXT"
            else:
                merged.at[idx, "gnomad_context_flag"] = "LOW_AF"
    return merged


def apply_optional_spliceai(merged: pd.DataFrame, spliceai_path: Path | None) -> pd.DataFrame:
    merged["spliceai_max_ds"] = float("nan")
    merged["spliceai_risk_flag"] = "NOT_PROVIDED"
    if spliceai_path is None:
        return merged
    sdf = pd.read_csv(spliceai_path, sep="\t" if spliceai_path.suffix.lower() == ".tsv" else ",")
    sdf["gene"] = sdf["gene"].astype(str).str.upper().str.strip()
    sdf["protein_variant"] = sdf["protein_variant"].astype(str).str.strip()
    lookup = sdf.set_index(["gene", "protein_variant"])
    for idx, r in merged.iterrows():
        key = (r["gene"], r["protein_variant"])
        if key in lookup.index:
            rec = lookup.loc[key]
            if isinstance(rec, pd.DataFrame):
                rec = rec.iloc[0]
            ds = float(rec.get("spliceai_max_ds", float("nan")))
            merged.at[idx, "spliceai_max_ds"] = ds
            if ds >= 0.80:
                merged.at[idx, "spliceai_risk_flag"] = "HIGH_SPLICE_RISK_GE_0.80"
            elif ds >= 0.50:
                merged.at[idx, "spliceai_risk_flag"] = "MODERATE_SPLICE_RISK_GE_0.50"
            elif ds >= 0.20:
                merged.at[idx, "spliceai_risk_flag"] = "LOW_SPLICE_RISK_GE_0.20"
            else:
                merged.at[idx, "spliceai_risk_flag"] = "MINIMAL_SPLICE_RISK"
    return merged


def write_chimerax_script(df: pd.DataFrame, out_path: Path) -> None:
    lines = [
        "# Auto-generated ChimeraX visualization script (protein-vus-phylo-3d-mapper v2.0)",
        "# Research Use Only — colors prioritized variants by Research Priority Tier.",
        "",
    ]
    for g in sorted(df["gene"].unique()):
        sub = df[(df["gene"] == g) & df["d_func_source_pdb"].notna() & (df["d_func_source_pdb"] != "")]
        if sub.empty:
            continue
        pdb_id = str(sub["d_func_source_pdb"].mode().iloc[0])
        lines.append(f"# --- {g} ({pdb_id}) ---")
        lines.append(f"open {pdb_id}")
        lines.append("color all #E2E8F0")
        for _, r in sub.iterrows():
            tier = str(r.get("research_priority_tier", "Tier3_Indeterminate_VUS"))
            col = TIER_COLORS_CHIMERAX.get(tier, "#94A3B8")
            pos = int(r["aa_pos"])
            lines.append(f"color :{pos} {col}")
            lines.append(f"show :{pos} atoms")
            lines.append(f"label :{pos}@CA text \"{g} {r['protein_variant']}\" height 1.2")
        lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def write_html_report(df: pd.DataFrame, out_path: Path, summary: Dict[str, Any]) -> None:
    cols = [
        "gene", "protein_variant", "clnsig_category", "research_priority_score",
        "research_priority_tier", "structural_context_summary", "d_direct_func_A",
        "d_partner_A", "exploratory_evo_only_code", "gnomad_context_flag", "spliceai_risk_flag",
    ]
    present = [c for c in cols if c in df.columns]
    th = "".join(f"<th>{html.escape(c)}</th>" for c in present)
    rows_html = []
    for _, r in df.iterrows():
        tds = "".join(f"<td>{html.escape(str(r[c]) if pd.notna(r[c]) else '-')}</td>" for c in present)
        rows_html.append(f"<tr>{tds}</tr>")
    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Structural Interpretation &amp; Research Priority Report</title>
<style>
  body {{ font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; background: #e7e7e7; color: #303030; max-width: 960px; margin: 0 auto; padding: 32px 18px; }}
  h1, h2 {{ color: #222; }}
  .alert {{ background: #f8f8f8; border: 1px solid #bababa; border-radius: 4px; padding: 12px 16px; margin: 16px 0; font-size: 14px; }}
  .wrap {{ overflow-x: auto; }}
  table {{ width: 100%; border-collapse: collapse; background: #f4f4f4; border: 2px solid #d4d4d4; font-size: 12px; }}
  th, td {{ border: 1px solid #d4d4d4; padding: 6px 8px; text-align: left; }}
  th {{ background: #ebebeb; }}
  code {{ background: transparent; border: none; padding: 0; font-family: ui-monospace, monospace; }}
</style>
</head>
<body>
  <h1>Structural Interpretation &amp; Research Priority Deliverable</h1>
  <div class="alert"><b>Research Use Only.</b> This output separates <code>Predicted Molecular Impact</code>, <code>Structural Context</code>, and <code>Research Priority</code> from clinical variant classification. Do not use for standalone clinical diagnosis without external population frequency (<code>gnomAD v4.1</code>), splicing (<code>SpliceAI</code>), segregation, and orthogonal functional assays.</div>
  <p><b>Variants matched:</b> {summary['n_matched']}/{summary['n_input']} &middot; <b>Double-counting audit:</b> <code>{summary['double_counting_audit']}</code></p>
  <div class="wrap"><table><thead><tr>{th}</tr></thead><tbody>{''.join(rows_html)}</tbody></table></div>
</body>
</html>
"""
    out_path.write_text(doc, encoding="utf-8")


def cmd_score_variants(args: argparse.Namespace) -> int:
    supported = load_supported_genes()
    inp = parse_input_variants(Path(args.input), supported)
    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)

    ref_path = Path(args.ref_csv) if getattr(args, "ref_csv", None) else (PROC_DIR / "clinvar_5gene_annotated.csv")
    if not ref_path.exists():
        raise FileNotFoundError(f"Reference table missing: {ref_path}. Run Stage 01-04 first.")
    ref = pd.read_csv(ref_path)
    ref["gene"] = ref["gene"].astype(str).str.upper().str.strip()
    ref["protein_variant"] = ref["protein_variant"].astype(str).str.strip()

    merged = inp.merge(ref, on=["gene", "protein_variant"], how="left")
    merged = apply_optional_gnomad(merged, Path(args.gnomad_tsv) if args.gnomad_tsv else None)
    merged = apply_optional_spliceai(merged, Path(args.spliceai_tsv) if args.spliceai_tsv else None)

    keep_cols = [
        "gene", "protein_variant", "aa_pos", "clnsig_category",
        "shannon_entropy", "ml_rate", "plddt", "d_dna_A", "d_ligand_A", "d_metal_A",
        "d_partner_A", "d_direct_func_A", "d_func_3d_A", "d_func_target_type", "d_func_source_pdb",
        "research_priority_score", "research_priority_tier", "structural_context_summary",
        "exploratory_evo_only_code", "exploratory_evo_only_pts", "independent_struct_hotspot_flag",
        "double_counting_audit", "am_pathogenicity", "am_class",
        "gnomad_af", "gnomad_faf95", "gnomad_context_flag",
        "spliceai_max_ds", "spliceai_risk_flag",
    ]
    final_cols = [c for c in keep_cols if c in merged.columns]
    out_csv = out_dir / "prioritized_variants.csv"
    merged[final_cols].to_csv(out_csv, index=False)

    n_matched = int(merged["research_priority_score"].notna().sum())
    summary = {
        "schema_version": "2.0",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "intended_use": "Research Use Only (Non-Clinical)",
        "input_file": str(args.input),
        "input_sha256": sha256_file(Path(args.input)),
        "reference_table": "data/processed/clinvar_5gene_annotated.csv",
        "reference_sha256": sha256_file(ref_path),
        "config_sha256": sha256_file(CONFIG_PATH),
        "n_input": int(len(inp)),
        "n_matched": n_matched,
        "gnomad_attached": args.gnomad_tsv is not None,
        "spliceai_attached": args.spliceai_tsv is not None,
        "double_counting_audit": "NONE_STRUCT_EXCLUDED_FROM_EVO_SCORE",
        "tier_counts": merged["research_priority_tier"].dropna().value_counts().to_dict(),
    }
    (out_dir / "triage_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    write_html_report(merged[final_cols], out_dir / "structural_interpretation_report.html", summary)

    if args.chimerax:
        write_chimerax_script(merged[merged["aa_pos"].notna()], out_dir / "chimerax_visualize.cxc")

    print(f"[CLI OK] Scored {n_matched}/{len(inp)} variants -> {out_dir}")
    return 0


def cmd_run_panel(args: argparse.Namespace) -> int:
    stages = [
        ["src/01_fetch_and_verify.py", "--config", str(args.config)] + (["--verify-only"] if args.verify_only else []),
        ["src/02_msa_phylo_conservation.py"],
        ["src/03_structural_3d_mapping.py"],
        ["src/04_vus_benchmark_triage.py"],
        ["src/05_generate_figures.py"],
        ["src/06_build_report.py"],
        ["src/07_scientific_audit.py"],
    ]
    for st in stages:
        print(f"[CLI] Running: {' '.join(st)}", flush=True)
        res = subprocess.run([sys.executable] + st, cwd=str(REPO_ROOT), check=False)
        if res.returncode != 0:
            return res.returncode
    return 0


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="protein-vus-mapper", description="General-purpose VUS research prioritization CLI (RUO).")
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run-panel", help="Execute full Stage 01-07 pipeline.")
    p_run.add_argument("--config", default="config/panel_config.json")
    p_run.add_argument("--verify-only", action="store_true")
    p_run.set_defaults(func=cmd_run_panel)

    p_score = sub.add_parser("score-variants", help="Annotate and prioritize user CSV/TSV/VCF variants.")
    p_score.add_argument("--input", required=True, help="Input CSV/TSV/VCF with gene and protein_variant.")
    p_score.add_argument("--output", required=True, help="Output directory for CSV, JSON, HTML, and optional .cxc.")
    p_score.add_argument("--gnomad-tsv", default=None, help="Optional gnomAD v4.1 AF/FAF95 lookup TSV.")
    p_score.add_argument("--spliceai-tsv", default=None, help="Optional SpliceAI max delta lookup TSV.")
    p_score.add_argument("--ref-csv", default=None, help="Optional path to annotated reference CSV.")
    p_score.add_argument("--chimerax", action="store_true", help="Export ChimeraX .cxc visualization script.")
    p_score.set_defaults(func=cmd_score_variants)

    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
