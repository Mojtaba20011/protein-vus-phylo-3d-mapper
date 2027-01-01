#!/usr/bin/env python3
"""
Audit-Runs-LAST reconciliation & SHA-256 lock for protein-vus-phylo-3d-mapper (v2.0).

Supports:
  - python src/reconcile_numbers.py               (runs full cross-artifact checks + writes SHA-256 lock)
  - python src/reconcile_numbers.py --verify-lock (verifies committed files match locked SHA-256 digests for CI)
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any, Dict, List

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results"
TABLES_DIR = RESULTS_DIR / "tables"
AUDITS_DIR = RESULTS_DIR / "audits" / "03_reviewer2_critic"
FIGURES_DIR = RESULTS_DIR / "figures"

TRACKED_FILES = [
    "config/panel_config.json",
    "config/dataset_manifest.lock.json",
    "requirements.txt",
    "environment.yml",
    "ruff.toml",
    "Dockerfile",
    "README.md",
    "docs/STUDY_DESIGN.md",
    "docs/PIPELINE_SPEC.md",
    "results/report.html",
    "results/tables/key_metrics.json",
    "results/tables/pipeline_summary_metrics.json",
    "results/tables/ch1_coordinate_forensics_summary.csv",
    "results/tables/external_coordinate_forensics_summary.csv",
    "results/tables/ortholog_provenance_audit.csv",
    "results/tables/paralog_conservation_audit.csv",
    "results/tables/iqtree_gene_models.csv",
    "results/tables/phylo_trimming_lba_audit.csv",
    "results/tables/structural_superposition_summary.csv",
    "results/tables/external_structural_superposition.csv",
    "results/tables/structural_traps_audit.csv",
    "results/tables/logo_model_benchmark.csv",
    "results/tables/logo_pairwise_tests.csv",
    "results/tables/per_gene_logo_performance.csv",
    "results/tables/model_calibration_summary.csv",
    "results/tables/model_likelihood_ratios.csv",
    "results/tables/external_validation_summary.csv",
    "results/tables/holo_enrichment_stratified.csv",
    "results/tables/clinvar_vus_prioritized_full.csv",
    "results/tables/top_actionable_vus_candidates.csv",
    "results/audits/02_hypothesis_auditor/hypothesis_audit_report.json",
    "results/audits/02_hypothesis_auditor/hypothesis_perturbation_matrix.csv",
    "results/demo_triage/prioritized_variants.csv",
    "results/demo_triage/triage_summary.json",
    "results/demo_triage/structural_interpretation_report.html",
    "results/demo_triage/chimerax_visualize.cxc",
    "results/figures/fig1_phylo_lba_paralog_audit.png",
    "results/figures/fig1_phylo_lba_paralog_audit.svg",
    "results/figures/fig2_alphafold_pae_vs_wwpdb_traps.png",
    "results/figures/fig2_alphafold_pae_vs_wwpdb_traps.svg",
    "results/figures/fig3_logo_benchmark_and_ablation.png",
    "results/figures/fig3_logo_benchmark_and_ablation.svg",
    "results/figures/fig4_clinical_vus_3d_phylo_triage.png",
    "results/figures/fig4_clinical_vus_3d_phylo_triage.svg",
]


TEXT_EXTS = {".json", ".md", ".csv", ".tsv", ".txt", ".html", ".svg", ".cxc", ".yml", ".yaml", ".toml", ".py", ".sh"}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    if path.suffix.lower() in TEXT_EXTS or path.name == "Dockerfile":
        data = path.read_bytes().replace(b"\r\n", b"\n")
        h.update(data)
        return h.hexdigest()
    with path.open("rb") as fh:
        while chunk := fh.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def verify_lock() -> int:
    lock_path = AUDITS_DIR / "reconciliation_audit.json"
    if not lock_path.exists():
        print(f"LOCK FAIL: missing {lock_path}")
        return 1
    data = json.loads(lock_path.read_text(encoding="utf-8"))
    locked: Dict[str, str] = data.get("tracked_file_sha256", {})
    if not locked:
        print("LOCK FAIL: empty tracked_file_sha256 manifest")
        return 1
    mismatches: List[str] = []
    for rel, exp_sha in locked.items():
        p = REPO_ROOT / rel
        if not p.exists():
            mismatches.append(f"MISSING: {rel}")
            continue
        cur_sha = _sha256(p)
        if cur_sha != exp_sha:
            mismatches.append(f"DRIFT: {rel} (got {cur_sha[:12]} != locked {exp_sha[:12]})")
    if mismatches:
        print(f"LOCK FAIL: {len(mismatches)} mismatch(es):")
        for m in mismatches:
            print(f"  - {m}")
        return 1
    print(f"LOCK PASS: {len(locked)}/{len(locked)} tracked files match SHA-256 lock.")
    return 0


def run_reconcile() -> int:
    blockers: List[Dict[str, str]] = []
    majors: List[Dict[str, str]] = []
    minors: List[Dict[str, str]] = []
    checks: List[Dict[str, Any]] = []

    def check(name: str, ok: bool, detail: str, severity: str = "BLOCKER") -> None:
        checks.append({"check": name, "pass": bool(ok), "detail": detail})
        if not ok:
            item = {"check": name, "detail": detail}
            if severity == "BLOCKER":
                blockers.append(item)
            elif severity == "MAJOR":
                majors.append(item)
            else:
                minors.append(item)

    km_path = TABLES_DIR / "key_metrics.json"
    check("key_metrics_exists", km_path.exists(), str(km_path))
    if not km_path.exists():
        return 1
    km = json.loads(km_path.read_text(encoding="utf-8"))

    # 1. Check required files exist & non-empty
    for rel in TRACKED_FILES:
        p = REPO_ROOT / rel
        check(f"exists::{rel}", p.exists() and p.stat().st_size > 0, f"size={p.stat().st_size if p.exists() else 0}")

    # 2. Check PTEN / all-gene ml_rate has zero NaNs (Stage 02 bug regression guard)
    par_df = pd.read_csv(TABLES_DIR / "paralog_conservation_audit.csv")
    check("paralog_no_nan_ml_rate", int(par_df["mean_ml_rate"].isna().sum()) == 0, f"n_nan={int(par_df['mean_ml_rate'].isna().sum())}")

    # 3. Check iqtree_pi_sites > 0 for all 5 genes (Stage 02 regex bug regression guard)
    iq_df = pd.read_csv(TABLES_DIR / "iqtree_gene_models.csv")
    check("iqtree_pi_sites_positive", bool((iq_df["iqtree_pi_sites"] > 0).all()), str(iq_df["iqtree_pi_sites"].tolist()))

    # 4. Check Newick n_tips exact range (Stage 02 Newick regex bug regression guard)
    lba_df = pd.read_csv(TABLES_DIR / "phylo_trimming_lba_audit.csv")
    check("lba_n_tips_reasonable", bool((lba_df["n_tips"].between(18, 25)).all()), str(lba_df["n_tips"].tolist()))

    # 5. Check zero peptide-bond self-motif artifacts (< 1.8 A) in primary 3D table
    s3d_path = REPO_ROOT / "data" / "processed" / "per_residue_3d_features.csv"
    if s3d_path.exists():
        s3d = pd.read_csv(s3d_path)
        n_cov = int((s3d["d_func_3d_A"] < 1.8).sum())
        check("no_covalent_motif_artifacts", n_cov == 0, f"count_lt_1.8A={n_cov}", severity="MAJOR")

    # 6. Check pairwise bootstrap p-floor consistency
    pw_df = pd.read_csv(TABLES_DIR / "logo_pairwise_tests.csv")
    bad_floor = [
        str(r["comparison"]) for _, r in pw_df.iterrows()
        if str(r["p_floor_note"]).startswith("< 0.0005") and float(r["paired_bootstrap_p"]) >= 0.0009
    ]
    check("bootstrap_p_floor_consistent", len(bad_floor) == 0, f"bad={bad_floor}")

    # 7. Check benchmark counts & M5 AUROC match README.md & report.html
    bm_df = pd.read_csv(TABLES_DIR / "logo_model_benchmark.csv")
    m5_auc = float(bm_df.loc[bm_df["model"] == "M5_Gated_Phylo_Holo3D", "auroc"].iloc[0])
    check("km_m5_auroc_sync", abs(m5_auc - float(km["logo_auroc_M5_Gated_Phylo_Holo3D"])) < 1e-6, f"{m5_auc} vs {km['logo_auroc_M5_Gated_Phylo_Holo3D']}")

    readme_txt = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    report_txt = (RESULTS_DIR / "report.html").read_text(encoding="utf-8")
    check("readme_has_m5_auroc", f"{m5_auc:.4f}" in readme_txt, f"expected {m5_auc:.4f} in README.md", severity="MAJOR")
    check("report_has_m5_auroc", f"{m5_auc:.4f}" in report_txt, f"expected {m5_auc:.4f} in report.html", severity="MAJOR")
    check("readme_no_reviewer2_badge", "Reviewer #2" not in readme_txt and "reviewer2_critic_report" not in readme_txt, "must stay local-only")
    check("readme_has_total_vus", f"{int(km['n_vus_total']):,}" in readme_txt, f"expected {int(km['n_vus_total']):,}", severity="MAJOR")
    check("report_has_all_5_genes", all(g in report_txt for g in ["TP53", "PTEN", "BRCA1", "GRIN2B", "MSH2"]), "all 5 genes in report.html")
    check("report_has_top_vus_all_5_genes", all(f">{g}<" in report_txt for g in ["TP53", "PTEN", "BRCA1", "GRIN2B", "MSH2"]), "all 5 genes in report tables")

    # 8. Check zero double-counting & RUO disclosure
    vus_df = pd.read_csv(TABLES_DIR / "clinvar_vus_prioritized_full.csv")
    check("zero_double_counting_audit", bool((vus_df["double_counting_audit"] == "NONE_STRUCT_EXCLUDED_FROM_EVO_SCORE").all()), "all rows tagged NONE")
    check("readme_has_ruo", "Research Use Only" in readme_txt, "explicit RUO boundary in README.md", severity="MAJOR")
    check("report_has_ruo", "Research Use Only" in report_txt, "explicit RUO boundary in report.html", severity="MAJOR")

    # Build SHA-256 lock
    tracked_hashes = {rel: _sha256(REPO_ROOT / rel) for rel in TRACKED_FILES if (REPO_ROOT / rel).exists()}

    AUDITS_DIR.mkdir(parents=True, exist_ok=True)
    audit_json = {
        "schema_version": "3.0",
        "project": str(REPO_ROOT),
        "severity_counts": {"BLOCKER": len(blockers), "MAJOR": len(majors), "MINOR": len(minors)},
        "checks_passed": sum(1 for c in checks if c["pass"]),
        "checks_total": len(checks),
        "blockers": blockers,
        "majors": majors,
        "minors": minors,
        "checks": checks,
        "tracked_file_sha256": tracked_hashes,
    }
    (AUDITS_DIR / "reconciliation_audit.json").write_text(json.dumps(audit_json, indent=2), encoding="utf-8")

    md_lines = [
        "# Automated Anti-Hallucination & Reconciliation Audit (v3.0)",
        "",
        f"- **Project:** `{REPO_ROOT}`",
        f"- **Checks Passed:** `{audit_json['checks_passed']}/{audit_json['checks_total']}`",
        f"- **Severity Summary:** `BLOCKER={len(blockers)} | MAJOR={len(majors)} | MINOR={len(minors)}`",
        f"- **Tracked files locked (SHA-256):** `{len(tracked_hashes)}`",
        "",
        "## Flagged Findings",
    ]
    if not (blockers or majors or minors):
        md_lines.append("- None detected.")
    else:
        for sev, lst in [("BLOCKER", blockers), ("MAJOR", majors), ("MINOR", minors)]:
            for item in lst:
                md_lines.append(f"- **[{sev}]** `{item['check']}`: {item['detail']}")
    (AUDITS_DIR / "reconciliation_audit.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    print(
        f"RECONCILE: {audit_json['checks_passed']}/{audit_json['checks_total']} passed | "
        f"BLOCKER={len(blockers)} MAJOR={len(majors)} MINOR={len(minors)} | Locked={len(tracked_hashes)}"
    )
    return 1 if (blockers or majors) else 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-lock", action="store_true", help="Verify tracked files against locked SHA-256 digests.")
    args = parser.parse_args()
    if args.verify_lock:
        return verify_lock()
    return run_reconcile()


if __name__ == "__main__":
    raise SystemExit(main())
