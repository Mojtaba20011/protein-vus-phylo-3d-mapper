#!/usr/bin/env python3
"""Unit tests for Newick tip parsing, IQ-TREE PI regex, CMH stratification, and p-floor consistency."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.contingency_tables import StratifiedTable

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_mod(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / rel)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_newick_parser_ignores_internal_ufboot_labels(tmp_path: Path) -> None:
    s02 = _load_mod("s02", "src/02_msa_phylo_conservation.py")
    nwk = "((Taxon_A:0.04,Taxon_B:0.06)85.5/99:0.02,(Taxon_C:0.05,OUTGROUP_CHORDATE_X:1.20)92.0/100:0.03);"
    tf = tmp_path / "test.treefile"
    tf.write_text(nwk, encoding="utf-8")
    metrics = s02.parse_newick_metrics(tf)
    assert metrics["n_tips"] == 4
    assert metrics["n_internal_labeled"] == 2
    assert metrics["n_dual_strong_nodes"] == 2
    assert np.isclose(metrics["median_ingroup_tip_bl"], 0.05, atol=1e-4)
    assert np.isclose(metrics["chordate_outgroup_bl"], 1.20, atol=1e-4)


def test_iqtree_pi_sites_regex_v24(tmp_path: Path) -> None:
    s02 = _load_mod("s02", "src/02_msa_phylo_conservation.py")
    iq = tmp_path / "test.iqtree"
    iq.write_text(
        "Best-fit model according to BIC: Q.mammal+I+G4\n"
        "Number of parsimony informative sites: 191\n"
        "Log-likelihood of the tree: -6067.4773\n"
        "Total tree length (sum of branch lengths): 5.1033\n",
        encoding="utf-8",
    )
    stats = s02.parse_iqtree_model_and_stats(iq)
    assert stats["best_model_bic"] == "Q.mammal+I+G4"
    assert stats["iqtree_pi_sites"] == 191


def test_cmh_stratification_controls_simpsons_paradox() -> None:
    # Gene 1 has mostly B/LB and OR=1.0; Gene 2 has mostly P/LP and OR=3.0
    t1 = np.array([[10, 90], [20, 180]], dtype=float)  # OR = 1.0
    t2 = np.array([[60, 40], [10, 20]], dtype=float)   # OR = 3.0
    st = StratifiedTable([t1, t2])
    assert 1.0 < float(st.oddsratio_pooled) < 3.0
    assert 0.0 <= float(st.test_null_odds().pvalue) <= 1.0


def test_two_sided_bootstrap_p_floor_note() -> None:
    pw_path = REPO_ROOT / "results" / "tables" / "logo_pairwise_tests.csv"
    if not pw_path.exists():
        return
    pw = pd.read_csv(pw_path)
    for _, r in pw.iterrows():
        note = str(r["p_floor_note"])
        p = float(r["paired_bootstrap_p"])
        assert not (note.startswith("< 0.0005") and p >= 0.0009)
