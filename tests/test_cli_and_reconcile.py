#!/usr/bin/env python3
"""Tests for general-purpose CLI (CSV/VCF/gnomAD/SpliceAI/ChimeraX) and SHA-256 reconciliation lock."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_cli_score_variants_demo_with_adapters(tmp_path: Path) -> None:
    ref = REPO_ROOT / "data" / "processed" / "clinvar_5gene_annotated.csv"
    extra_args = []
    if not ref.exists():
        # Build a tiny synthetic reference CSV so CI tests the full CLI without data/processed
        syn_ref = tmp_path / "syn_ref.csv"
        syn_ref.write_text(
            "gene,protein_variant,aa_pos,clnsig_category,shannon_entropy,ml_rate,plddt,"
            "d_dna_A,d_ligand_A,d_metal_A,d_partner_A,d_direct_func_A,d_func_3d_A,d_func_target_type,"
            "d_func_source_pdb,research_priority_score,research_priority_tier,structural_context_summary,"
            "exploratory_evo_only_code,exploratory_evo_only_pts,independent_struct_hotspot_flag,"
            "double_counting_audit,am_pathogenicity,am_class\n"
            "TP53,R175C,175,VUS,0.0,0.05,96.6,4.9,,3.1,,3.1,3.1,METAL,1TUP,0.95,"
            "Tier1_HighPriority_Assay,DIRECT_HOLO_6A:METAL,EVO_PP3_Mod(+2),2,True,"
            "NONE_STRUCT_EXCLUDED_FROM_EVO_SCORE,0.92,LPath\n",
            encoding="utf-8",
        )
        extra_args = ["--ref-csv", str(syn_ref)]
    out_dir = tmp_path / "cli_out"
    res = subprocess.run(
        [
            sys.executable, "-m", "src.cli", "score-variants",
            "--input", str(REPO_ROOT / "tests" / "fixtures" / "demo_variants.csv"),
            "--output", str(out_dir),
            "--gnomad-tsv", str(REPO_ROOT / "tests" / "fixtures" / "demo_gnomad.tsv"),
            "--spliceai-tsv", str(REPO_ROOT / "tests" / "fixtures" / "demo_spliceai.tsv"),
            "--chimerax",
        ] + extra_args,
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stderr
    assert (out_dir / "prioritized_variants.csv").exists()
    assert (out_dir / "triage_summary.json").exists()
    assert (out_dir / "structural_interpretation_report.html").exists()
    assert (out_dir / "chimerax_visualize.cxc").exists()
    summary = json.loads((out_dir / "triage_summary.json").read_text(encoding="utf-8"))
    assert summary["double_counting_audit"] == "NONE_STRUCT_EXCLUDED_FROM_EVO_SCORE"
    assert summary["gnomad_attached"] is True
    assert summary["spliceai_attached"] is True
    assert summary["n_matched"] >= 1


def test_cli_rejects_unsupported_gene(tmp_path: Path) -> None:
    bad_csv = tmp_path / "bad.csv"
    bad_csv.write_text("gene,protein_variant\nFAKEGENE,A1V\n", encoding="utf-8")
    res = subprocess.run(
        [
            sys.executable, "-m", "src.cli", "score-variants",
            "--input", str(bad_csv),
            "--output", str(tmp_path / "bad_out"),
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode != 0
    assert "Unsupported gene" in (res.stderr + res.stdout)


def test_reconciliation_verify_lock() -> None:
    lock = REPO_ROOT / "results" / "audits" / "03_reviewer2_critic" / "reconciliation_audit.json"
    if not lock.exists():
        pytest.skip("Reconciliation lock not written yet")
    res = subprocess.run(
        [sys.executable, "src/reconcile_numbers.py", "--verify-lock"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    assert "LOCK PASS" in res.stdout
