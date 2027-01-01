#!/usr/bin/env python3
"""Unit tests for hardened mmCIF parsing and gap-aware BLOSUM62 semi-global alignment."""

from __future__ import annotations

import gzip
import importlib.util
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_s03():
    spec = importlib.util.spec_from_file_location("s03", REPO_ROOT / "src" / "03_structural_3d_mapping.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_mmcif_parser_ins_code_modified_aa_occupancy_and_hg(tmp_path: Path) -> None:
    s03 = _load_s03()
    cif_text = """data_TEST
loop_
_atom_site.group_PDB
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.type_symbol
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM CA . ALA A 1 . 0.0 0.0 0.0 1.0 C 100 A 1
ATOM CA . GLY A 2 A 3.8 0.0 0.0 1.0 C 100 A 1
ATOM CA . SER A 3 B 7.6 0.0 0.0 1.0 C 100 A 1
ATOM CB A SER A 3 B 1.0 1.0 1.0 0.35 C 100 A 1
ATOM CB B SER A 3 B 9.0 9.0 9.0 0.65 C 100 A 1
ATOM HG . CYS A 4 . 2.0 2.0 2.0 1.0 S 101 A 1
ATOM H . CYS A 4 . 2.1 2.1 2.1 1.0 H 101 A 1
HETATM CA . SEP B 1 . 5.0 0.0 0.0 1.0 C 6 B 1
HETATM P . SEP B 1 . 6.0 0.0 0.0 1.0 P 6 B 1
HETATM CA . MSE B 2 . 8.0 0.0 0.0 1.0 C 7 B 1
HETATM ZN . ZN C . . 15.0 0.0 0.0 1.0 ZN 200 C 1
HETATM O . HOH D . . 25.0 0.0 0.0 1.0 O 300 D 1
#
"""
    cif_gz = tmp_path / "synthetic.cif.gz"
    with gzip.open(cif_gz, "wt", encoding="utf-8") as fh:
        fh.write(cif_text)

    ca_by_chain, prot_all, res_heavy, lig_all, _ = s03.parse_mmcif_atoms(cif_gz)

    # 1. Insertion codes stay distinct (100, 100A, 100B)
    chain_a_keys = [(s, ic, aa) for s, ic, aa, _ in ca_by_chain["A"]]
    assert chain_a_keys == [(100, "", "A"), (100, "A", "G"), (100, "B", "S")]

    # 2. Occupancy-based altloc chooses B (0.65 -> [9,9,9]), NOT A (0.35 -> [1,1,1])
    cb_coords = res_heavy[("A", 100, "B")]
    assert any(np.allclose(c, [9.0, 9.0, 9.0]) for c in cb_coords)
    assert not any(np.allclose(c, [1.0, 1.0, 1.0]) for c in cb_coords)

    # 3. Heavy atom HG (type_symbol=S) kept; real H (type_symbol=H) filtered out
    assert len(res_heavy[("A", 101, "")]) == 1

    # 4. HETATM modified polymer AAs (SEP, MSE) routed into chain B, NOT into lig_all!
    assert "SEP" not in lig_all
    assert "MSE" not in lig_all
    assert [(s, aa) for s, _, aa, _ in ca_by_chain["B"]] == [(6, "S"), (7, "M")]
    assert len(prot_all["B"]) == 3
    assert "ZN" in lig_all
    assert "HOH" not in lig_all


def test_gap_aware_semi_global_aligner_handles_indel_and_mismatch() -> None:
    s03 = _load_s03()
    full_seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALEHHHHHH"
    # Create fragment with: N-terminal truncation, 2-aa internal deletion, 1-aa insertion, and 1 point mismatch
    frag_seq = "KQRQISFVKSHFSRQL" + "GLIEVQAPILSRVGDGTQ" + "XX" + "DNLSGAEKAVQVTVKALPDAQ"
    frag_seq = frag_seq.replace("XX", "GG")

    diag = s03.semi_global_align_with_diagnostics(frag_seq, full_seq)
    mapping = diag["mapping"]
    # Mapping must be strictly monotonic
    keys = sorted(mapping.keys())
    vals = [mapping[k] for k in keys]
    assert vals == sorted(vals)
    assert len(set(vals)) == len(vals)
    assert diag["n_deletions"] >= 2
    assert diag["n_insertions"] >= 2
    assert diag["n_mismatches"] >= 1
    assert diag["identity_frac"] >= 0.90
    assert diag["mapping_confidence"] in ("HIGH", "MEDIUM")


def test_real_1t29_sep_rescued_if_present() -> None:
    cif = REPO_ROOT / "data" / "raw" / "1T29.cif.gz"
    if not cif.exists():
        pytest.skip("1T29.cif.gz not present in CI checkout")
    s03 = _load_s03()
    ca_by_chain, prot_all, res_heavy, lig_all, _ = s03.parse_mmcif_atoms(cif)
    assert "SEP" not in lig_all
    assert ("B", 6, "") in res_heavy
    assert len(res_heavy[("B", 6, "")]) == 10
    assert len(prot_all["B"]) > 0
