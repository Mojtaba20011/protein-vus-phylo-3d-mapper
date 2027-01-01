#!/usr/bin/env python3
"""
Stage 03: AlphaFold DB pLDDT/PAE Quality Gating, Hardened wwPDB mmCIF Parsing,
          Gap-Aware Semi-Global Alignment (Bio.Align.PairwiseAligner / BLOSUM62),
          Exact Kabsch SVD 3D Superposition, and Non-Self Decomposed Holo Distances (H3).

Key v2.0 upgrades:
  - mmCIF residue key includes insertion code: (chain, seq_num, ins_code).
  - Modified polymer amino acids (MSE, SEP, TPO, PTR, SEC, CSO, MLY, KCX, HYP, LLP)
    are classified as protein chain residues BEFORE HETATM ligand routing (fixes 1T29 SEP
    and 1LM8 HYP partner omission).
  - Occupancy-based alternate-conformer selection (highest occupancy wins).
  - Hydrogen filtering relies on type_symbol in {"H", "D"} (never drops HG heavy atoms).
  - True gap-aware semi-global alignment via Bio.Align.PairwiseAligner (BLOSUM62).
  - Self-chain curated motif ranges are stored as boolean flags ONLY (eliminates the
    1.33 A peptide-bond artifact in d_func_3d_A).
  - Non-self heavy-atom distances are decomposed into d_dna_A, d_ligand_A, d_metal_A,
    d_partner_A, d_direct_func_A, and d_func_3d_A.

Outputs:
  - data/processed/per_residue_3d_features.csv
  - data/processed/per_residue_3d_features_external.csv
  - results/tables/structural_superposition_summary.csv
  - results/tables/external_structural_superposition.csv
  - results/tables/structural_traps_audit.csv
"""

from __future__ import annotations

import gzip
import json
import re
import shlex
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.spatial import cKDTree

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw"
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
CONFIG_PATH = REPO_ROOT / "config" / "panel_config.json"

AA3_TO_1: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Common modified polymer amino acids
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y", "SEC": "U",
    "CSO": "C", "MLY": "K", "KCX": "K", "HYP": "P", "LLP": "K",
}

DNA_RNA_RES = {"DA", "DT", "DG", "DC", "DU", "A", "U", "G", "C", "I"}
BLOSUM_VALID_AA = set("ARNDCQEGHILKMFPSTWYVBZX*")
HYDROGEN_NAME_RE = re.compile(r"^[0-9]?H(?![GOF]$)", re.IGNORECASE)

ResKey = Tuple[str, int, str]  # (chain_id, seq_num, ins_code)


def load_wwpdb_configs(config_path: Path = CONFIG_PATH) -> List[Dict[str, Any]]:
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    out: List[Dict[str, Any]] = []
    for item in cfg["wwpdb_configs"]:
        entry = dict(item)
        entry["ligands"] = set(entry.get("ligands", []))
        entry["metals"] = set(entry.get("metals", []))
        mrange = entry.get("curated_motif_range")
        entry["curated_motif_range"] = tuple(mrange) if mrange else None
        out.append(entry)
    return out


def parse_alphafold_pdb(pdb_path: Path) -> Tuple[str, np.ndarray, np.ndarray, np.ndarray]:
    """Return (seq, ca_coords [L,3], cb_coords [L,3], plddt [L])."""
    res_atoms: Dict[int, Dict[str, np.ndarray]] = defaultdict(dict)
    res_plddt: Dict[int, float] = {}
    res_aa: Dict[int, str] = {}

    with pdb_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            atom = line[12:16].strip()
            if atom not in ("CA", "CB"):
                continue
            resseq = int(line[22:26].strip())
            resname = line[17:20].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfac = float(line[60:66])
            res_atoms[resseq][atom] = np.array([x, y, z], dtype=np.float64)
            if atom == "CA":
                res_plddt[resseq] = bfac
                res_aa[resseq] = AA3_TO_1.get(resname, "X")

    keys = sorted(res_aa.keys())
    seq = "".join(res_aa[k] for k in keys)
    ca = np.array([res_atoms[k]["CA"] for k in keys], dtype=np.float64)
    cb = np.array([res_atoms[k].get("CB", res_atoms[k]["CA"]) for k in keys], dtype=np.float64)
    plddt = np.array([res_plddt[k] for k in keys], dtype=np.float64)
    return seq, ca, cb, plddt


def parse_pae_json(pae_path: Path, expected_len: int) -> np.ndarray:
    data = json.loads(pae_path.read_text(encoding="utf-8"))
    if isinstance(data, list):
        data = data[0]
    if "predicted_aligned_error" in data:
        mat = np.array(data["predicted_aligned_error"], dtype=np.float32)
    elif "pae" in data:
        mat = np.array(data["pae"], dtype=np.float32)
    else:
        raise ValueError(f"Unknown PAE JSON schema in {pae_path.name}: keys={list(data.keys())}")
    if mat.shape != (expected_len, expected_len):
        raise ValueError(f"PAE shape mismatch in {pae_path.name}: {mat.shape} vs ({expected_len}, {expected_len})")
    return mat


def compute_cb_contacts(
    cb: np.ndarray,
    plddt: np.ndarray,
    pae: np.ndarray,
    cutoff: float = 8.0,
    min_sep: int = 3,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute naive and pLDDT/PAE-gated C-beta contact counts plus IDR-to-folded distances."""
    L = len(cb)
    tree = cKDTree(cb)
    pairs = tree.query_pairs(r=cutoff, output_type="ndarray")
    n_naive = np.zeros(L, dtype=np.int32)
    n_gated = np.zeros(L, dtype=np.int32)
    if len(pairs) > 0:
        i_idx = pairs[:, 0]
        j_idx = pairs[:, 1]
        sep_ok = np.abs(i_idx - j_idx) >= min_sep
        i_idx = i_idx[sep_ok]
        j_idx = j_idx[sep_ok]
        np.add.at(n_naive, i_idx, 1)
        np.add.at(n_naive, j_idx, 1)

        sym_pae = 0.5 * (pae[i_idx, j_idx] + pae[j_idx, i_idx])
        gate_ok = (plddt[i_idx] >= 70.0) & (plddt[j_idx] >= 70.0) & (sym_pae <= 10.0)
        gi = i_idx[gate_ok]
        gj = j_idx[gate_ok]
        np.add.at(n_gated, gi, 1)
        np.add.at(n_gated, gj, 1)

    min_dist_to_folded = np.full(L, np.nan, dtype=np.float64)
    folded_mask = plddt >= 70.0
    if np.any(folded_mask):
        ftree = cKDTree(cb[folded_mask])
        idr_mask = plddt < 50.0
        if np.any(idr_mask):
            d, _ = ftree.query(cb[idr_mask], k=1)
            min_dist_to_folded[idr_mask] = d
    return n_naive, n_gated, min_dist_to_folded


def _altloc_rank(alt: str) -> Tuple[int, str]:
    if alt in ("", ".", "?"):
        return (0, "")
    return (1, alt)


def _is_hydrogen_atom(elem: str, atom_name: str) -> bool:
    if elem:
        return elem.upper() in ("H", "D")
    return bool(HYDROGEN_NAME_RE.match(atom_name))


def _is_valid_int(val: str) -> bool:
    try:
        int(val)
        return True
    except (TypeError, ValueError):
        return False


def parse_mmcif_atoms(
    cif_gz_path: Path,
) -> Tuple[
    Dict[str, List[Tuple[int, str, str, np.ndarray]]],
    Dict[str, List[np.ndarray]],
    Dict[ResKey, List[np.ndarray]],
    Dict[str, List[np.ndarray]],
    List[np.ndarray],
]:
    """
    Hardened zero-dependency mmCIF _atom_site parser.
    - Selects model 1 for multi-model NMR ensembles (e.g., 1JM7).
    - Keeps the highest-occupancy conformer per atom (tie-break: '.'/'?' < 'A' < 'B'...).
    - Uses (chain, seq_num, ins_code) residue keys so insertion codes never collide.
    - Routes modified polymer amino acids (MSE, SEP, TPO, PTR, HYP, etc.) with numeric
      label_seq_id into protein chains BEFORE HETATM ligand classification.
    - Filters hydrogens via type_symbol in {'H', 'D'} (preserving HG/HO/HF heavy atoms).

    Returns:
      - protein_ca_by_chain: chain_id -> sorted list of (seq_num, ins_code, aa1, xyz)
      - protein_all_by_chain: chain_id -> list of heavy atom xyz
      - res_heavy_by_key: (chain_id, seq_num, ins_code) -> list of heavy atom xyz
      - ligand_by_comp: comp_id -> list of heavy atom xyz (non-polymer HETATM)
      - dna_rna_coords: list of nucleic acid heavy atom xyz
    """
    col_names: List[str] = []
    in_atom_loop = False
    reading_headers = False
    idx_map: Dict[str, int] = {}
    first_model: Optional[str] = None

    # Deduplicate alternate conformers by occupancy before aggregating
    # key: (kind, chain, snum, ins_code, comp, atom_name) -> (occ, -alt_rank_tuple_proxy, xyz)
    selected_atoms: Dict[Tuple[str, str, int, str, str, str], Tuple[float, Tuple[int, str], np.ndarray]] = {}
    dna_selected: Dict[Tuple[str, int, str, str, str], Tuple[float, Tuple[int, str], np.ndarray]] = {}
    lig_selected: Dict[Tuple[str, str, int, str, str, str], Tuple[float, Tuple[int, str], np.ndarray]] = {}

    with gzip.open(cif_gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            if line == "loop_":
                if in_atom_loop:
                    break
                reading_headers = True
                col_names = []
                continue
            if reading_headers:
                if line.startswith("_atom_site."):
                    col_names.append(line.split(".", 1)[1].strip())
                    in_atom_loop = True
                    continue
                elif in_atom_loop:
                    reading_headers = False
                    idx_map = {c: i for i, c in enumerate(col_names)}
                else:
                    if not line.startswith("_"):
                        reading_headers = False
                    continue
            if in_atom_loop:
                if line.startswith("#") or line.startswith("_") or line.startswith("data_"):
                    break
                try:
                    parts = line.split() if ("'" not in line and '"' not in line) else shlex.split(line)
                except ValueError:
                    parts = line.split()
                if len(parts) < len(col_names):
                    continue

                m_idx = idx_map.get("pdbx_PDB_model_num")
                if m_idx is not None:
                    mnum = parts[m_idx]
                    if first_model is None:
                        first_model = mnum
                    elif mnum != first_model:
                        continue

                group = parts[idx_map["group_PDB"]]
                atom_name = parts[idx_map["label_atom_id"]].strip('"')
                comp = parts[idx_map["label_comp_id"]].strip('"').upper()
                elem = parts[idx_map["type_symbol"]].strip('"') if "type_symbol" in idx_map else ""

                if _is_hydrogen_atom(elem, atom_name):
                    continue

                alt = parts[idx_map["label_alt_id"]].strip('"') if "label_alt_id" in idx_map else "."
                occ_raw = parts[idx_map["occupancy"]] if "occupancy" in idx_map else "1.0"
                try:
                    occ = float(occ_raw)
                except ValueError:
                    occ = 1.0

                chain = parts[idx_map.get("auth_asym_id", idx_map["label_asym_id"])].strip('"')
                seq_raw = parts[idx_map.get("auth_seq_id", idx_map["label_seq_id"])].strip('"')
                label_seq_raw = parts[idx_map["label_seq_id"]].strip('"') if "label_seq_id" in idx_map else seq_raw
                ins_raw = parts[idx_map["pdbx_PDB_ins_code"]].strip('"') if "pdbx_PDB_ins_code" in idx_map else ""
                ins_code = "" if ins_raw in (".", "?") else ins_raw

                xyz = np.array(
                    [float(parts[idx_map["Cartn_x"]]), float(parts[idx_map["Cartn_y"]]), float(parts[idx_map["Cartn_z"]])],
                    dtype=np.float64,
                )
                arank = _altloc_rank(alt)

                try:
                    snum = int(seq_raw)
                except ValueError:
                    snum = -999999

                # 1. Polymer protein residues FIRST (including modified AAs flagged as HETATM with integer label_seq_id)
                is_polymer_aa = comp in AA3_TO_1 and (group == "ATOM" or _is_valid_int(label_seq_raw))
                if is_polymer_aa and snum != -999999:
                    akey = ("PROT", chain, snum, ins_code, comp, atom_name)
                    prev = selected_atoms.get(akey)
                    if prev is None or occ > prev[0] or (occ == prev[0] and arank < prev[1]):
                        selected_atoms[akey] = (occ, arank, xyz)
                    continue

                # 2. Nucleic acids (DNA/RNA)
                if comp in DNA_RNA_RES and group == "ATOM":
                    dkey = (chain, snum, ins_code, comp, atom_name)
                    prev = dna_selected.get(dkey)
                    if prev is None or occ > prev[0] or (occ == prev[0] and arank < prev[1]):
                        dna_selected[dkey] = (occ, arank, xyz)
                    continue

                # 3. Non-water ligands / metals / cofactors
                if group == "HETATM" and comp not in ("HOH", "WAT"):
                    # Deduplicate altlocs across occupancy for ligands too
                    lkey_dedup = (comp, chain, snum, ins_code, atom_name, "LIG")
                    prev = lig_selected.get(lkey_dedup)
                    if prev is None or occ > prev[0] or (occ == prev[0] and arank < prev[1]):
                        lig_selected[lkey_dedup] = (occ, arank, xyz)
                    continue

    ca_seen: Dict[ResKey, Tuple[str, np.ndarray]] = {}
    prot_all: Dict[str, List[np.ndarray]] = defaultdict(list)
    res_heavy: Dict[ResKey, List[np.ndarray]] = defaultdict(list)
    for (_, chain, snum, ins_code, comp, atom_name), (_, _, xyz) in selected_atoms.items():
        prot_all[chain].append(xyz)
        rkey: ResKey = (chain, snum, ins_code)
        res_heavy[rkey].append(xyz)
        if atom_name == "CA":
            if rkey not in ca_seen:
                ca_seen[rkey] = (AA3_TO_1[comp], xyz)

    ca_by_chain: Dict[str, List[Tuple[int, str, str, np.ndarray]]] = defaultdict(list)
    for (ch, snum, ins_code), (aa1, xyz) in ca_seen.items():
        ca_by_chain[ch].append((snum, ins_code, aa1, xyz))
    for ch in ca_by_chain:
        ca_by_chain[ch].sort(key=lambda t: (t[0], t[1]))

    lig_all: Dict[str, List[np.ndarray]] = defaultdict(list)
    for (comp, _, _, _, _, _), (_, _, xyz) in lig_selected.items():
        lig_all[comp].append(xyz)

    dna_coords = [xyz for _, _, xyz in dna_selected.values()]
    return dict(ca_by_chain), dict(prot_all), dict(res_heavy), dict(lig_all), dna_coords


def _make_semi_global_aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    # Free terminal gaps for true semi-global fragment-to-full-length protein mapping
    aligner.open_left_gap_score = 0.0
    aligner.extend_left_gap_score = 0.0
    aligner.open_right_gap_score = 0.0
    aligner.extend_right_gap_score = 0.0
    return aligner


def _sanitize_seq(seq: str) -> str:
    return "".join(c if c in BLOSUM_VALID_AA else "X" for c in seq.upper())


def semi_global_align_with_diagnostics(frag_seq: str, full_seq: str) -> Dict[str, Any]:
    """
    True gap-aware semi-global alignment of PDB fragment sequence (length m)
    to canonical UniProt sequence (length n) using Bio.Align.PairwiseAligner (BLOSUM62).
    Returns monotonic frag_idx0 -> uniprot_idx0 mapping plus alignment QC diagnostics.
    """
    q = _sanitize_seq(frag_seq)
    t = _sanitize_seq(full_seq)
    m, n = len(q), len(t)
    if m == 0 or n == 0:
        return {
            "mapping": {},
            "identity_frac": 0.0,
            "coverage_frac": 0.0,
            "n_matches": 0,
            "n_mismatches": 0,
            "n_insertions": 0,
            "n_deletions": 0,
            "n_unmapped": m,
            "mapping_confidence": "LOW",
        }

    aligner = _make_semi_global_aligner()
    aln = aligner.align(q, t)[0]
    blocks_q = aln.aligned[0]
    blocks_t = aln.aligned[1]

    mapping: Dict[int, int] = {}
    n_matches = 0
    n_mismatches = 0
    n_insertions = 0  # extra residues in fragment not present in UniProt
    n_deletions = 0   # internal gaps in fragment (missing residues in PDB)

    for b_idx, ((qs, qe), (ts, te)) in enumerate(zip(blocks_q, blocks_t)):
        for i, j in zip(range(qs, qe), range(ts, te)):
            mapping[int(i)] = int(j)
            if q[i] == t[j]:
                n_matches += 1
            else:
                n_mismatches += 1
        if b_idx > 0:
            prev_qe = int(blocks_q[b_idx - 1][1])
            prev_te = int(blocks_t[b_idx - 1][1])
            n_insertions += max(0, int(qs) - prev_qe)
            n_deletions += max(0, int(ts) - prev_te)

    n_aligned = len(mapping)
    identity_frac = n_matches / max(n_aligned, 1)
    coverage_frac = n_aligned / max(m, 1)
    n_unmapped = m - n_aligned

    if identity_frac >= 0.95 and coverage_frac >= 0.90:
        conf = "HIGH"
    elif identity_frac >= 0.80 and coverage_frac >= 0.70:
        conf = "MEDIUM"
    else:
        conf = "LOW"

    return {
        "mapping": mapping,
        "identity_frac": identity_frac,
        "coverage_frac": coverage_frac,
        "n_matches": n_matches,
        "n_mismatches": n_mismatches,
        "n_insertions": n_insertions,
        "n_deletions": n_deletions,
        "n_unmapped": n_unmapped,
        "mapping_confidence": conf,
    }


def semi_global_align_fragment_to_uniprot(frag_seq: str, full_seq: str) -> Tuple[Dict[int, int], float]:
    """Backward-compatible wrapper returning (frag_idx0 -> uniprot_idx0, identity_frac)."""
    diag = semi_global_align_with_diagnostics(frag_seq, full_seq)
    return diag["mapping"], float(diag["identity_frac"])


def kabsch_superpose(P: np.ndarray, Q: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    """Optimal rigid-body transform (R, t) aligning P onto Q minimizing RMSD."""
    assert P.shape == Q.shape and P.shape[0] >= 3
    cp = P.mean(axis=0)
    cq = Q.mean(axis=0)
    P0 = P - cp
    Q0 = Q - cq
    H = P0.T @ Q0
    U, _, Vt = np.linalg.svd(H)
    d = np.linalg.det(U @ Vt)
    D = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    R = U @ D @ Vt
    t = cq - cp @ R
    P_aln = P @ R + t
    rmsd = float(np.sqrt(np.mean(np.sum((P_aln - Q) ** 2, axis=1))))
    return R, t, rmsd


def load_domain_masks(panel: pd.DataFrame) -> Tuple[Dict[str, Set[int]], Dict[str, Set[int]], Dict[str, Set[int]]]:
    dom = pd.read_csv(PROC_DIR / "uniprot_domain_features.csv")
    genes = [str(g) for g in panel["gene"]]
    tm_map: Dict[str, Set[int]] = {g: set() for g in genes}
    dom_map: Dict[str, Set[int]] = {g: set() for g in genes}
    active_map: Dict[str, Set[int]] = {g: set() for g in genes}
    for _, r in dom.iterrows():
        g = str(r["gene"])
        if g not in dom_map:
            continue
        ft = str(r["feature_type"])
        st, en = int(r["start"]), int(r["end"])
        if ft in ("Transmembrane", "Intramembrane"):
            tm_map[g].update(range(st, en + 1))
        if ft in ("Active site", "Binding site", "DNA binding", "Zinc finger"):
            active_map[g].update(range(st, en + 1))
        if ft in ("Domain", "DNA binding", "Zinc finger", "Active site", "Binding site", "Transmembrane", "Intramembrane", "Motif"):
            dom_map[g].update(range(st, en + 1))
    return tm_map, dom_map, active_map


def _min_dist(tree: Optional[cKDTree], arr: np.ndarray) -> float:
    if tree is None:
        return float("inf")
    d, _ = tree.query(arr, k=1)
    return float(np.min(d))


def main() -> int:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    panel_all = pd.read_csv(PROC_DIR / "gene_panel_manifest.csv")
    if "cohort_role" not in panel_all.columns:
        panel_all["cohort_role"] = "primary"
    pdb_configs = load_wwpdb_configs(CONFIG_PATH)
    tm_map, dom_map, active_map = load_domain_masks(panel_all)

    af_data: Dict[str, Dict[str, object]] = {}
    gene_res_rows: Dict[str, pd.DataFrame] = {}

    for _, prow in panel_all.iterrows():
        gene = str(prow["gene"])
        acc = str(prow["uniprot"])
        af_ver = int(prow["alphafold_version"])
        pdb_path = RAW_DIR / f"AF-{acc}-F1-model_v{af_ver}.pdb"
        pae_path = RAW_DIR / f"AF-{acc}-F1-predicted_aligned_error_v{af_ver}.json"

        print(f"[Stage 03] Parsing AlphaFold v{af_ver} + PAE for {gene} ({acc})...", flush=True)
        seq, ca, cb, plddt = parse_alphafold_pdb(pdb_path)
        pae = parse_pae_json(pae_path, len(seq))
        n_naive, n_gated, d_idr_fold = compute_cb_contacts(cb, plddt, pae, cutoff=8.0, min_sep=3)

        af_data[gene] = {"seq": seq, "ca": ca, "cb": cb, "plddt": plddt, "pae": pae}

        L = len(seq)
        gene_res_rows[gene] = pd.DataFrame({
            "gene": gene,
            "uniprot": acc,
            "aa_pos": np.arange(1, L + 1, dtype=np.int32),
            "human_aa": list(seq),
            "plddt": np.round(plddt, 2),
            "is_idr_plddt_lt50": plddt < 50.0,
            "is_confident_plddt_ge70": plddt >= 70.0,
            "is_tm_or_pore": [p in tm_map[gene] for p in range(1, L + 1)],
            "is_uniprot_domain": [p in dom_map[gene] for p in range(1, L + 1)],
            "is_uniprot_active_or_binding": [p in active_map[gene] for p in range(1, L + 1)],
            "in_curated_functional_motif": False,
            "n_cb_naive_8A": n_naive,
            "n_cb_gated_8A": n_gated,
            "idr_min_dist_to_folded_A": np.round(d_idr_fold, 3),
            "d_dna_A": np.full(L, np.nan, dtype=np.float64),
            "d_ligand_A": np.full(L, np.nan, dtype=np.float64),
            "d_metal_A": np.full(L, np.nan, dtype=np.float64),
            "d_partner_A": np.full(L, np.nan, dtype=np.float64),
            "d_direct_func_A": np.full(L, np.nan, dtype=np.float64),
            "d_func_3d_A": np.full(L, np.nan, dtype=np.float64),
            "d_func_target_type": "",
            "d_func_source_pdb": "",
            "in_wwpdb_resolved": False,
        })

    sup_rows_primary: List[Dict[str, object]] = []
    sup_rows_external: List[Dict[str, object]] = []

    for cfg in pdb_configs:
        gene = str(cfg["gene"])
        pdb_id = str(cfg["pdb_id"])
        cohort_role = str(cfg.get("cohort_role", "primary"))
        if gene not in af_data:
            continue
        cif_path = RAW_DIR / f"{pdb_id}.cif.gz"
        print(f"[Stage 03] Parsing wwPDB {pdb_id} [{cohort_role}] for {gene} ({cfg['role']})...", flush=True)
        ca_by_chain, prot_all, res_heavy, lig_all, dna_coords = parse_mmcif_atoms(cif_path)

        af_seq = str(af_data[gene]["seq"])
        af_ca = af_data[gene]["ca"]
        assert isinstance(af_ca, np.ndarray)

        target_chains: List[str] = []
        chain_maps: Dict[str, Dict[int, int]] = {}
        chain_diags: Dict[str, Dict[str, Any]] = {}

        for ch, ca_list in ca_by_chain.items():
            if len(ca_list) < 35:
                continue
            has_ins = any(ic != "" for _, ic, _, _ in ca_list)
            direct_map = {
                i: (snum - 1)
                for i, (snum, ic, aa1, _) in enumerate(ca_list)
                if ic == "" and 1 <= snum <= len(af_seq) and af_seq[snum - 1] == aa1
            }
            direct_ident = len(direct_map) / max(len(ca_list), 1)

            if (not has_ins) and direct_ident >= 0.95:
                fmap = direct_map
                diag = {
                    "mapping_method": "direct_auth_seq_id",
                    "identity_frac": direct_ident,
                    "coverage_frac": direct_ident,
                    "n_matches": len(direct_map),
                    "n_mismatches": len(ca_list) - len(direct_map),
                    "n_insertions": 0,
                    "n_deletions": 0,
                    "n_unmapped": len(ca_list) - len(direct_map),
                    "mapping_confidence": "HIGH",
                }
            else:
                fseq = "".join(t[2] for t in ca_list)
                raw_diag = semi_global_align_with_diagnostics(fseq, af_seq)
                fmap = raw_diag.pop("mapping")
                raw_diag["mapping_method"] = "blosum62_semi_global_aligner"
                diag = raw_diag

            if len(fmap) >= 35 and float(diag["identity_frac"]) >= 0.80:
                target_chains.append(ch)
                chain_maps[ch] = fmap
                chain_diags[ch] = diag

        if not target_chains:
            raise RuntimeError(f"Could not match cognate {gene} chain inside wwPDB {pdb_id}!")

        pref_ch = cfg.get("preferred_chain")
        if pref_ch and pref_ch in target_chains:
            best_chain = str(pref_ch)
        else:
            best_chain = max(target_chains, key=lambda c: len(chain_maps[c]))
        best_map = chain_maps[best_chain]
        best_diag = chain_diags[best_chain]

        ca_list = ca_by_chain[best_chain]
        exp_pts = np.array([ca_list[i][3] for i in sorted(best_map.keys())], dtype=np.float64)
        af_pts = np.array([af_ca[best_map[i]] for i in sorted(best_map.keys())], dtype=np.float64)
        _, _, rmsd = kabsch_superpose(exp_pts, af_pts)

        # Build 4 strictly NON-SELF heavy-atom target clouds
        dna_pts = list(dna_coords) if cfg["use_dna"] else []
        lig_pts: List[np.ndarray] = []
        metal_pts: List[np.ndarray] = []
        partner_pts: List[np.ndarray] = []
        func_sources: List[str] = []

        for lcode in sorted(cfg["ligands"]):
            if lcode in lig_all and lig_all[lcode]:
                lig_pts.extend(lig_all[lcode])
                func_sources.append(f"LIG:{lcode}({len(lig_all[lcode])})")
        for mcode in sorted(cfg["metals"]):
            if mcode in lig_all and lig_all[mcode]:
                metal_pts.extend(lig_all[mcode])
                func_sources.append(f"METAL:{mcode}({len(lig_all[mcode])})")
        if dna_pts:
            func_sources.append(f"DNA({len(dna_pts)})")
        if cfg["use_partner_chains"]:
            partner_chains = [ch for ch in prot_all if ch not in target_chains]
            for pch in partner_chains:
                partner_pts.extend(prot_all[pch])
            if partner_pts:
                func_sources.append(f"PARTNER({len(partner_chains)}ch,{len(partner_pts)}at)")

        dna_tree = cKDTree(np.array(dna_pts, dtype=np.float64)) if dna_pts else None
        lig_tree = cKDTree(np.array(lig_pts, dtype=np.float64)) if lig_pts else None
        metal_tree = cKDTree(np.array(metal_pts, dtype=np.float64)) if metal_pts else None
        partner_tree = cKDTree(np.array(partner_pts, dtype=np.float64)) if partner_pts else None

        df_g = gene_res_rows[gene]
        # Store curated functional motif ONLY as a boolean annotation (never inside d_func_3d_A!)
        mrange = cfg.get("curated_motif_range")
        if mrange is not None:
            ms, me = int(mrange[0]), int(mrange[1])
            df_g.loc[(df_g["aa_pos"] >= ms) & (df_g["aa_pos"] <= me), "in_curated_functional_motif"] = True

        # Aggregate minimum NON-SELF distance across all cognate chains
        per_uni: Dict[int, Dict[str, float]] = {}
        for ch in target_chains:
            cm = chain_maps[ch]
            cl = ca_by_chain[ch]
            for i_idx, u_idx0 in cm.items():
                snum, ins_code, _, ca_xyz = cl[i_idx]
                atoms = res_heavy.get((ch, snum, ins_code), [ca_xyz])
                arr = np.array(atoms, dtype=np.float64)
                slot = per_uni.setdefault(
                    u_idx0,
                    {"DNA": float("inf"), "LIGAND": float("inf"), "METAL": float("inf"), "PARTNER": float("inf")},
                )
                slot["DNA"] = min(slot["DNA"], _min_dist(dna_tree, arr))
                slot["LIGAND"] = min(slot["LIGAND"], _min_dist(lig_tree, arr))
                slot["METAL"] = min(slot["METAL"], _min_dist(metal_tree, arr))
                slot["PARTNER"] = min(slot["PARTNER"], _min_dist(partner_tree, arr))
                df_g.at[u_idx0, "in_wwpdb_resolved"] = True

        n_within_6 = 0
        n_direct_within_6 = 0
        for u_idx0, ddict in per_uni.items():
            for col_name, key in [("d_dna_A", "DNA"), ("d_ligand_A", "LIGAND"), ("d_metal_A", "METAL"), ("d_partner_A", "PARTNER")]:
                val = ddict[key]
                if np.isfinite(val):
                    cur = df_g.at[u_idx0, col_name]
                    if pd.isna(cur) or val < float(cur):
                        df_g.at[u_idx0, col_name] = round(val, 3)

            d_direct = min(ddict["DNA"], ddict["LIGAND"], ddict["METAL"])
            if np.isfinite(d_direct):
                if d_direct <= 6.0:
                    n_direct_within_6 += 1
                cur_dir = df_g.at[u_idx0, "d_direct_func_A"]
                if pd.isna(cur_dir) or d_direct < float(cur_dir):
                    df_g.at[u_idx0, "d_direct_func_A"] = round(d_direct, 3)

            best_type, d_min = min(ddict.items(), key=lambda kv: kv[1])
            if np.isfinite(d_min):
                if d_min <= 6.0:
                    n_within_6 += 1
                cur_f = df_g.at[u_idx0, "d_func_3d_A"]
                if pd.isna(cur_f) or d_min < float(cur_f):
                    df_g.at[u_idx0, "d_func_3d_A"] = round(d_min, 3)
                    df_g.at[u_idx0, "d_func_target_type"] = best_type
                    df_g.at[u_idx0, "d_func_source_pdb"] = pdb_id

        total_func_atoms = len(dna_pts) + len(lig_pts) + len(metal_pts) + len(partner_pts)
        row_out = {
            "gene": gene,
            "pdb_id": pdb_id,
            "role": cfg["role"],
            "best_chain": best_chain,
            "n_target_chains": len(target_chains),
            "n_aligned_ca": len(best_map),
            "mapping_method": best_diag["mapping_method"],
            "alignment_coverage_pct": round(100.0 * float(best_diag["coverage_frac"]), 1),
            "seq_identity_pct": round(100.0 * float(best_diag["identity_frac"]), 1),
            "n_mismatches": int(best_diag["n_mismatches"]),
            "n_insertions": int(best_diag["n_insertions"]),
            "n_deletions": int(best_diag["n_deletions"]),
            "n_unmapped_residues": int(best_diag["n_unmapped"]),
            "mapping_confidence": str(best_diag["mapping_confidence"]),
            "kabsch_rmsd_A": round(rmsd, 3),
            "functional_atoms_count": total_func_atoms,
            "functional_sources": ";".join(func_sources),
            "n_residues_within_6A": n_within_6,
            "n_residues_direct_within_6A": n_direct_within_6,
        }
        if cohort_role == "primary":
            sup_rows_primary.append(row_out)
        else:
            sup_rows_external.append(row_out)

        print(
            f"  [OK] {pdb_id} ({gene} ch.{best_chain}, {len(target_chains)} cognate): aligned={len(best_map)} CA "
            f"({row_out['seq_identity_pct']}% id, cov={row_out['alignment_coverage_pct']}%, method={row_out['mapping_method']}), "
            f"RMSD={rmsd:.3f} A | <=6A={n_within_6} (direct={n_direct_within_6}) | {', '.join(func_sources)}",
            flush=True,
        )

    primary_genes = list(panel_all[panel_all["cohort_role"] == "primary"]["gene"])
    external_genes = list(panel_all[panel_all["cohort_role"] == "external_validation"]["gene"])

    all_3d = pd.concat([gene_res_rows[g] for g in primary_genes], ignore_index=True)
    # Sanity invariant: non-self heavy-atom distance must not contain peptide-bond 1.33 A artifacts
    cov_artifacts = all_3d[all_3d["d_func_3d_A"] < 1.8]
    if len(cov_artifacts) > 0:
        print(f"  [WARN] {len(cov_artifacts)} residue(s) with non-self d_func_3d_A < 1.8 A (check metal coordination):", flush=True)
        print(cov_artifacts[["gene", "aa_pos", "human_aa", "d_func_3d_A", "d_func_target_type", "d_func_source_pdb"]].to_string(index=False))

    all_3d.to_csv(PROC_DIR / "per_residue_3d_features.csv", index=False)
    pd.DataFrame(sup_rows_primary).to_csv(TABLES_DIR / "structural_superposition_summary.csv", index=False)

    if external_genes:
        ext_3d = pd.concat([gene_res_rows[g] for g in external_genes], ignore_index=True)
        ext_3d.to_csv(PROC_DIR / "per_residue_3d_features_external.csv", index=False)
        pd.DataFrame(sup_rows_external).to_csv(TABLES_DIR / "external_structural_superposition.csv", index=False)

    # H3 Quantitative Structural Traps Audit (primary 5 genes)
    clin = pd.read_csv(PROC_DIR / "clinvar_5gene_missense_canonical.csv")
    merged = clin.merge(all_3d, on=["gene", "aa_pos"], how="left")

    trap_rows: List[Dict[str, object]] = []
    for gene in primary_genes:
        g_res = all_3d[all_3d["gene"] == gene]
        g_var = merged[merged["gene"] == gene]
        g_blb = g_var[g_var["clnsig_category"] == "Benign_LB"]
        g_plp = g_var[g_var["clnsig_category"] == "Pathogenic_LP"]

        n_idr = int(g_res["is_idr_plddt_lt50"].sum())
        idr_pct = round(100.0 * n_idr / len(g_res), 1)
        idr_false_contacts_res = int((g_res["is_idr_plddt_lt50"] & (g_res["n_cb_naive_8A"] >= 4)).sum())
        idr_spurious_near_folded = int((g_res["is_idr_plddt_lt50"] & (g_res["idr_min_dist_to_folded_A"] < 10.0)).sum())
        blb_in_idr = int((g_blb["is_idr_plddt_lt50"] == True).sum())
        blb_in_idr_false_contact = int(((g_blb["is_idr_plddt_lt50"] == True) & (g_blb["n_cb_naive_8A"] >= 4)).sum())

        plp_with_d = g_plp["d_func_3d_A"].dropna()
        blb_with_d = g_blb["d_func_3d_A"].dropna()
        plp_le6 = int((plp_with_d <= 6.0).sum())
        blb_le6 = int((blb_with_d <= 6.0).sum())

        trap_rows.append({
            "gene": gene,
            "protein_len": len(g_res),
            "n_idr_res_plddt_lt50": n_idr,
            "pct_idr_res": idr_pct,
            "idr_res_with_naive_contacts_ge4": idr_false_contacts_res,
            "idr_res_spurious_near_folded_lt10A": idr_spurious_near_folded,
            "blb_variants_total": len(g_blb),
            "blb_variants_in_idr": blb_in_idr,
            "blb_idr_false_contacts_ge4": blb_in_idr_false_contact,
            "plp_mean_naive_contacts": round(float(g_plp["n_cb_naive_8A"].mean()), 2) if len(g_plp) else float("nan"),
            "blb_mean_naive_contacts": round(float(g_blb["n_cb_naive_8A"].mean()), 2) if len(g_blb) else float("nan"),
            "plp_mean_gated_contacts": round(float(g_plp["n_cb_gated_8A"].mean()), 2) if len(g_plp) else float("nan"),
            "blb_mean_gated_contacts": round(float(g_blb["n_cb_gated_8A"].mean()), 2) if len(g_blb) else float("nan"),
            "plp_resolved_holo_n": len(plp_with_d),
            "plp_within_6A_func": plp_le6,
            "plp_within_6A_pct": round(100.0 * plp_le6 / max(len(plp_with_d), 1), 1),
            "blb_resolved_holo_n": len(blb_with_d),
            "blb_within_6A_func": blb_le6,
            "blb_within_6A_pct": round(100.0 * blb_le6 / max(len(blb_with_d), 1), 1),
        })

    tdf = pd.DataFrame(trap_rows)
    tdf.to_csv(TABLES_DIR / "structural_traps_audit.csv", index=False)

    print("\n=== STAGE 03 STRUCTURAL TRAPS SUMMARY ===")
    print(tdf[["gene", "pct_idr_res", "idr_res_with_naive_contacts_ge4", "blb_idr_false_contacts_ge4", "plp_within_6A_pct", "blb_within_6A_pct"]].to_string(index=False))

    g2b_var = merged[merged["gene"] == "GRIN2B"]
    tm_plp = g2b_var[(g2b_var["is_tm_or_pore"] == True) & (g2b_var["clnsig_category"] == "Pathogenic_LP")]
    glob_plp = g2b_var[(g2b_var["is_tm_or_pore"] == False) & (g2b_var["is_confident_plddt_ge70"] == True) & (g2b_var["clnsig_category"] == "Pathogenic_LP")]
    if len(tm_plp) and len(glob_plp):
        print(
            f"\n[GRIN2B TM Paradox] TM/pore P/LP n={len(tm_plp)} mean_naive_Cβ={tm_plp['n_cb_naive_8A'].mean():.2f} "
            f"vs globular confident P/LP n={len(glob_plp)} mean_naive_Cβ={glob_plp['n_cb_naive_8A'].mean():.2f}",
            flush=True,
        )
    print("\n[DONE] Stage 03 complete.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
