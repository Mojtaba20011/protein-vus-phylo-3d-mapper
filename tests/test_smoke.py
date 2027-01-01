#!/usr/bin/env python3
"""Lightweight CI smoke test (<15s) requiring no internet or external binaries."""

from __future__ import annotations

import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))


def test_config_and_lockfile_present() -> None:
    cfg = json.loads((REPO_ROOT / "config" / "panel_config.json").read_text(encoding="utf-8"))
    assert len(cfg["primary_panel"]) == 5
    assert len(cfg["external_validation_panel"]) == 2
    assert len(cfg["wwpdb_configs"]) == 8
    lock = json.loads((REPO_ROOT / "config" / "dataset_manifest.lock.json").read_text(encoding="utf-8"))
    assert len(lock["files"]) > 20


def test_core_structural_and_triage_invariants() -> None:
    import importlib.util

    s04_spec = importlib.util.spec_from_file_location("s04", REPO_ROOT / "src" / "04_vus_benchmark_triage.py")
    assert s04_spec and s04_spec.loader
    s04 = importlib.util.module_from_spec(s04_spec)
    s04_spec.loader.exec_module(s04)

    # Zero double-counting: M3 evolutionary features must be strictly disjoint from structural features
    assert set(s04.FEATURE_SETS["M3_Clean_Phylo"]).isdisjoint(s04.STRUCTURAL_FEATURES)
    assert s04.grantham("R", "W") == 101.0
    assert s04.blosum62("C", "C") == 9.0
