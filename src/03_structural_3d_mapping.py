#!/usr/bin/env python3
"""
Stage 03: AlphaFold DB v6 pLDDT/PAE Quality Gating, Zero-Dependency wwPDB mmCIF Parsing,
          Exact Kabsch SVD 3D Superposition, and Structural Trap Audits (H3).

Covers all 6 experimental wwPDB complexes mapped to the 5-gene panel:
  - TP53   (1TUP): DNA-binding domain + DNA duplex + structural Zn2+
  - PTEN   (1D5R): Phosphatase/C2 + active-site TLA tartrate + P-loop (H123-R130)
  - BRCA1  (1JM7): RING heterodimer with BARD1 + 2 Zn2+ ions
  - BRCA1  (1T29): Tandem BRCT domain + BACH1 phosphopeptide ligand
  - GRIN2B (7EU8): Cryo-EM human GluN1-GluN2B NMDA receptor transmembrane ion channel
  - MSH2   (2O8B): MutS-alpha (MSH2-MSH6) heterodimer + DNA + ADP/Mg2+

Outputs:
  - data/processed/per_residue_3d_features.csv
  - results/tables/structural_superposition_summary.csv
  - results/tables/structural_traps_audit.csv
"""

from __future__ import annotations

import gzip
import json
import math
import shlex
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw"
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y", "SEC": "U",
}

DNA_RNA_RES = {"DA", "DT", "DG", "DC", "DU", "A", "U", "G", "C", "I"}

# Experimental wwPDB structure configurations (all target chain selection done dynamically via sequence identity)
PDB_CONFIGS: List[Dict[str, object]] = [
    {"gene": "TP53", "uniprot": "P04637", "pdb_id": "1TUP", "ligands": {"ZN"}, "use_dna": True, "use_partner_chains": False, "motif_range": None, "role": "DBD + DNA duplex + Zn2+"},
    {"gene": "PTEN", "uniprot": "P60484", "pdb_id": "1D5R", "ligands": {"TLA"}, "use_dna": False, "use_partner_chains": False, "motif_range": (123, 130), "role": "Phosphatase/C2 + TLA/P-loop"},
    {"gene": "BRCA1", "uniprot": "P38398", "pdb_id": "1JM7", "ligands": {"ZN"}, "use_dna": False, "use_partner_chains": True, "motif_range": None, "role": "RING-BARD1 heterodimer + 2 Zn2+"},
    {"gene": "BRCA1", "uniprot": "P38398", "pdb_id": "1T29", "ligands": set(), "use_dna": False, "use_partner_chains": True, "motif_range": None, "role": "Tandem BRCT + BACH1 phosphopeptide"},
    {"gene": "GRIN2B", "uniprot": "Q13224", "pdb_id": "7EU8", "ligands": {"ZN", "CA", "MG"}, "use_dna": False, "use_partner_chains": True, "motif_range": (610, 658), "role": "Cryo-EM GluN1-GluN2B TM channel"},
    {"gene": "MSH2", "uniprot": "P43246", "pdb_id": "2O8B", "ligands": {"ADP", "MG"}, "use_dna": True, "use_partner_chains": True, "motif_range": (670, 677), "role": "MutS-alpha + DNA + ADP/Mg2+"},
]


def parse_alphafold_pdb(pdb_path: Path) -> Tuple[str, np.ndarray, np.ndarray, np.ndarray]:
    """
    Returns (seq, ca_coords [L,3], cb_coords [L,3], plddt [L]).
    Uses CA coordinates as fallback for GLY when computing CB proxy.
    """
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


def compute_cb_contacts(cb: np.ndarray, plddt: np.ndarray, pae: np.ndarray, cutoff: float = 8.0, min_sep: int = 3) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Returns:
      - n_naive: ungated monomer C-beta contact count within cutoff (|i-j| >= min_sep)
      - n_gated: quality-gated contact count requiring pLDDT_i>=70, pLDDT_j>=70, sym_PAE<=10 A
      - min_dist_idr_to_folded: for residues with pLDDT<50, min distance (A) to any folded pLDDT>=70 residue
    """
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


def parse_mmcif_atoms(cif_gz_path: Path) -> Tuple[Dict[str, List[Tuple[int, str, np.ndarray]]], Dict[str, List[np.ndarray]], Dict[Tuple[str, int], List[np.ndarray]], Dict[str, List[np.ndarray]], List[np.ndarray]]:
    """
    Lightweight zero-dependency mmCIF _atom_site parser.
    Takes model 1 (if multi-model NMR like 1JM7) and altloc A/'.'.
    Returns:
      - protein_ca_by_chain: chain_id -> sorted list of (seq_id, aa1, xyz)
      - protein_all_by_chain: chain_id -> list of heavy atom xyz
      - res_heavy_by_chain: (chain_id, seq_id) -> list of heavy atom xyz
      - ligand_by_comp: comp_id -> list of xyz (HETATM)
      - dna_rna_coords: list of xyz (nucleic acid atoms)
    """
    col_names: List[str] = []
    in_atom_loop = False
    reading_headers = False
    idx_map: Dict[str, int] = {}
    first_model: Optional[str] = None

    ca_seen: Dict[Tuple[str, int], Tuple[str, np.ndarray]] = {}
    prot_all: Dict[str, List[np.ndarray]] = defaultdict(list)
    res_heavy: Dict[Tuple[str, int], List[np.ndarray]] = defaultdict(list)
    lig_all: Dict[str, List[np.ndarray]] = defaultdict(list)
    dna_coords: List[np.ndarray] = []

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
                    # Fall through to parse first data row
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

                alt = parts[idx_map["label_alt_id"]] if "label_alt_id" in idx_map else "."
                if alt not in (".", "?", "A"):
                    continue

                group = parts[idx_map["group_PDB"]]
                atom_name = parts[idx_map["label_atom_id"]].strip('"')
                comp = parts[idx_map["label_comp_id"]].strip('"')
                # Use auth_asym_id for intuitive chain grouping; fallback to label_asym_id
                chain = parts[idx_map.get("auth_asym_id", idx_map["label_asym_id"])]
                seq_raw = parts[idx_map.get("auth_seq_id", idx_map["label_seq_id"])]
                x = float(parts[idx_map["Cartn_x"]])
                y = float(parts[idx_map["Cartn_y"]])
                z = float(parts[idx_map["Cartn_z"]])
                xyz = np.array([x, y, z], dtype=np.float64)

                # Ignore hydrogens to keep distance checks fast and heavy-atom standard
                elem = parts[idx_map["type_symbol"]] if "type_symbol" in idx_map else ""
                if elem == "H" or atom_name.startswith("H"):
                    continue

                if group == "HETATM":
                    if comp not in ("HOH", "WAT"):
                        lig_all[comp].append(xyz)
                    continue

                if comp in DNA_RNA_RES:
                    dna_coords.append(xyz)
                    continue

                if comp in AA3_TO_1:
                    prot_all[chain].append(xyz)
                    try:
                        snum = int(seq_raw)
                    except ValueError:
                        continue
                    res_heavy[(chain, snum)].append(xyz)
                    if atom_name == "CA":
                        key = (chain, snum)
                        if key not in ca_seen:
                            ca_seen[key] = (AA3_TO_1[comp], xyz)

    ca_by_chain: Dict[str, List[Tuple[int, str, np.ndarray]]] = defaultdict(list)
    for (ch, snum), (aa1, xyz) in ca_seen.items():
        ca_by_chain[ch].append((snum, aa1, xyz))
    for ch in ca_by_chain:
        ca_by_chain[ch].sort(key=lambda t: t[0])
    return dict(ca_by_chain), dict(prot_all), dict(res_heavy), dict(lig_all), dna_coords


def semi_global_align_fragment_to_uniprot(frag_seq: str, full_seq: str) -> Tuple[Dict[int, int], float]:
    """
    Map a contiguous experimental PDB chain sequence (frag_seq, length m) to the
    canonical full-length UniProt sequence (full_seq, length n) using fast
    local/semi-global k-mer seed anchoring + linear gap-aware refinement.
    Returns (dict: frag_idx0 -> uniprot_idx0, identity_frac).
    """
    m = len(frag_seq)
    n = len(full_seq)
    if m == 0 or n == 0:
        return {}, 0.0

    # Find dominant diagonal offset using 4-mer hits (handles Cryo-EM multi-domain gaps cleanly)
    k = 4
    index: Dict[str, List[int]] = defaultdict(list)
    for j in range(n - k + 1):
        index[full_seq[j : j + k]].append(j)

    offset_votes: Dict[int, int] = defaultdict(int)
    for i in range(m - k + 1):
        mer = frag_seq[i : i + k]
        for j in index.get(mer, ()):
            offset_votes[j - i] += 1

    if not offset_votes:
        return {}, 0.0

    # Pick exact-match anchors per residue using the best offset(s)
    best_offsets = sorted(offset_votes.items(), key=lambda x: x[1], reverse=True)[:5]
    # Check if the single best offset gives strong identity (true cognate chain vs paralog)
    mapping: Dict[int, int] = {}
    used_uni: Set[int] = set()
    for off, votes in best_offsets:
        if votes < 4:
            continue
        # Only accept offset if it maps at least 8 residues identically
        hits = []
        for i in range(m):
            j = i + off
            if 0 <= j < n and frag_seq[i] == full_seq[j]:
                hits.append((i, j))
        if len(hits) >= 8:
            for i, j in hits:
                if i not in mapping and j not in used_uni:
                    mapping[i] = j
                    used_uni.add(j)

    ident = len(mapping) / max(m, 1)
    return mapping, ident


def kabsch_superpose(P: np.ndarray, Q: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    """
    Optimal rigid-body transform (R, t) aligning P onto Q minimizing RMSD:
      P_aligned = P @ R + t
    """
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


def load_tm_and_domain_masks(panel: pd.DataFrame) -> Tuple[Dict[str, Set[int]], Dict[str, Set[int]]]:
    dom = pd.read_csv(PROC_DIR / "uniprot_domain_features.csv")
    tm_map: Dict[str, Set[int]] = {str(g): set() for g in panel["gene"]}
    dom_map: Dict[str, Set[int]] = {str(g): set() for g in panel["gene"]}
    for _, r in dom.iterrows():
        g = str(r["gene"])
        ft = str(r["feature_type"])
        st, en = int(r["start"]), int(r["end"])
        if ft in ("Transmembrane", "Intramembrane"):
            tm_map[g].update(range(st, en + 1))
        if ft in ("Domain", "DNA binding", "Zinc finger", "Active site", "Binding site", "Transmembrane", "Intramembrane", "Motif"):
            dom_map[g].update(range(st, en + 1))
    return tm_map, dom_map


def main() -> int:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    panel = pd.read_csv(PROC_DIR / "gene_panel_manifest.csv")
    tm_map, dom_map = load_tm_and_domain_masks(panel)

    # Load AlphaFold v6 features per gene
    af_data: Dict[str, Dict[str, object]] = {}
    gene_res_rows: Dict[str, pd.DataFrame] = {}

    for _, prow in panel.iterrows():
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
        df = pd.DataFrame({
            "gene": gene,
            "uniprot": acc,
            "aa_pos": np.arange(1, L + 1, dtype=np.int32),
            "human_aa": list(seq),
            "plddt": np.round(plddt, 2),
            "is_idr_plddt_lt50": plddt < 50.0,
            "is_confident_plddt_ge70": plddt >= 70.0,
            "is_tm_or_pore": [p in tm_map[gene] for p in range(1, L + 1)],
            "is_uniprot_domain": [p in dom_map[gene] for p in range(1, L + 1)],
            "n_cb_naive_8A": n_naive,
            "n_cb_gated_8A": n_gated,
            "idr_min_dist_to_folded_A": np.round(d_idr_fold, 3),
            "d_func_3d_A": np.full(L, np.nan, dtype=np.float64),
            "d_func_source_pdb": "",
            "in_wwpdb_resolved": False,
        })
        gene_res_rows[gene] = df

    # Process all 6 experimental wwPDB structures & exact Kabsch SVD superposition
    sup_rows: List[Dict[str, object]] = []
    for cfg in PDB_CONFIGS:
        gene = str(cfg["gene"])
        pdb_id = str(cfg["pdb_id"])
        cif_path = RAW_DIR / f"{pdb_id}.cif.gz"
        print(f"[Stage 03] Parsing wwPDB {pdb_id} for {gene} ({cfg['role']})...", flush=True)
        ca_by_chain, prot_all, res_heavy, lig_all, dna_coords = parse_mmcif_atoms(cif_path)

        af_seq = str(af_data[gene]["seq"])
        af_ca = af_data[gene]["ca"]
        assert isinstance(af_ca, np.ndarray)

        # Identify cognate target chains: prefer exact 1-based UniProt auth_seq_id numbering (>=95% exact match)
        target_chains: List[str] = []
        chain_maps: Dict[str, Dict[int, int]] = {}
        chain_idents: Dict[str, float] = {}
        for ch, ca_list in ca_by_chain.items():
            if len(ca_list) < 35:
                continue
            direct_map = {
                i: (snum - 1)
                for i, (snum, aa1, _) in enumerate(ca_list)
                if 1 <= snum <= len(af_seq) and af_seq[snum - 1] == aa1
            }
            direct_ident = len(direct_map) / max(len(ca_list), 1)
            if direct_ident >= 0.95:
                fmap, ident = direct_map, direct_ident
            else:
                fseq = "".join(t[1] for t in ca_list)
                fmap, ident = semi_global_align_fragment_to_uniprot(fseq, af_seq)
            if len(fmap) >= 35 and ident >= 0.80:
                target_chains.append(ch)
                chain_maps[ch] = fmap
                chain_idents[ch] = ident

        if not target_chains:
            raise RuntimeError(f"Could not match cognate {gene} chain inside wwPDB {pdb_id}!")

        # Select representative chain for Kabsch RMSD summary (in 1TUP, prefer DNA-bound chain B)
        if pdb_id == "1TUP" and "B" in target_chains:
            best_chain = "B"
        else:
            best_chain = max(target_chains, key=lambda c: len(chain_maps[c]))
        best_map = chain_maps[best_chain]
        best_ident = chain_idents[best_chain]

        # Run Kabsch SVD superposition between representative experimental chain CA and AlphaFold CA
        ca_list = ca_by_chain[best_chain]
        exp_pts = np.array([ca_list[i][2] for i in sorted(best_map.keys())], dtype=np.float64)
        af_pts = np.array([af_ca[best_map[i]] for i in sorted(best_map.keys())], dtype=np.float64)
        _, _, rmsd = kabsch_superpose(exp_pts, af_pts)

        # Build external non-self functional target atom cloud (ligands, ions, DNA, partner chains)
        ext_pts: List[np.ndarray] = []
        func_sources: List[str] = []

        lig_set: Set[str] = cfg["ligands"]  # type: ignore[assignment]
        for lcode in sorted(lig_set):
            if lcode in lig_all and len(lig_all[lcode]) > 0:
                ext_pts.extend(lig_all[lcode])
                func_sources.append(f"LIG:{lcode}({len(lig_all[lcode])})")

        if cfg["use_dna"] and dna_coords:
            ext_pts.extend(dna_coords)
            func_sources.append(f"DNA({len(dna_coords)})")

        if cfg["use_partner_chains"]:
            partner_chains = [ch for ch in prot_all if ch not in target_chains]
            n_p_atoms = 0
            for pch in partner_chains:
                ext_pts.extend(prot_all[pch])
                n_p_atoms += len(prot_all[pch])
            if n_p_atoms > 0:
                func_sources.append(f"PARTNER({len(partner_chains)}ch,{n_p_atoms}at)")

        # Collect motif heavy atoms per cognate chain (for non-motif neighbor distance)
        mrange = cfg["motif_range"]
        motif_pts: List[np.ndarray] = []
        if mrange is not None:
            ms, me = int(mrange[0]), int(mrange[1])  # type: ignore[index]
            for ch in target_chains:
                cm = chain_maps[ch]
                cl = ca_by_chain[ch]
                for i_idx, u_idx0 in cm.items():
                    if ms <= (u_idx0 + 1) <= me:
                        snum = cl[i_idx][0]
                        motif_pts.extend(res_heavy.get((ch, snum), [cl[i_idx][2]]))
            if motif_pts:
                func_sources.append(f"MOTIF:{ms}-{me}({len(motif_pts)}at)")

        ext_tree = cKDTree(np.array(ext_pts, dtype=np.float64)) if ext_pts else None
        motif_tree = cKDTree(np.array(motif_pts, dtype=np.float64)) if motif_pts else None
        df_g = gene_res_rows[gene]

        # Compute minimum heavy-atom distance across ALL cognate target chains (captures side-chain & DNA-bound chain contacts)
        min_dist_by_uni: Dict[int, float] = {}
        for ch in target_chains:
            cm = chain_maps[ch]
            cl = ca_by_chain[ch]
            for i_idx, u_idx0 in cm.items():
                snum = cl[i_idx][0]
                atoms = res_heavy.get((ch, snum), [cl[i_idx][2]])
                arr = np.array(atoms, dtype=np.float64)
                d_min = float("inf")
                if ext_tree is not None:
                    d_ext, _ = ext_tree.query(arr, k=1)
                    d_min = min(d_min, float(np.min(d_ext)))
                # For motif distance, exclude residue's own position so active-site residues retain real inter-atomic ligand/partner distances
                in_motif = (mrange is not None) and (int(mrange[0]) <= (u_idx0 + 1) <= int(mrange[1]))  # type: ignore[index]
                if (not in_motif) and motif_tree is not None:
                    d_mot, _ = motif_tree.query(arr, k=1)
                    d_min = min(d_min, float(np.min(d_mot)))
                if d_min < float("inf"):
                    prev = min_dist_by_uni.get(u_idx0, float("inf"))
                    if d_min < prev:
                        min_dist_by_uni[u_idx0] = d_min
                df_g.at[u_idx0, "in_wwpdb_resolved"] = True

        n_within_6 = 0
        for u_idx0, d_val in min_dist_by_uni.items():
            if d_val <= 6.0:
                n_within_6 += 1
            cur = df_g.at[u_idx0, "d_func_3d_A"]
            if pd.isna(cur) or float(d_val) < float(cur):
                df_g.at[u_idx0, "d_func_3d_A"] = round(float(d_val), 3)
                df_g.at[u_idx0, "d_func_source_pdb"] = pdb_id

        total_func_atoms = len(ext_pts) + len(motif_pts)
        sup_rows.append({
            "gene": gene,
            "pdb_id": pdb_id,
            "role": cfg["role"],
            "best_chain": best_chain,
            "n_target_chains": len(target_chains),
            "n_aligned_ca": len(best_map),
            "seq_identity_pct": round(100.0 * best_ident, 1),
            "kabsch_rmsd_A": round(rmsd, 3),
            "functional_atoms_count": total_func_atoms,
            "functional_sources": ";".join(func_sources),
            "n_residues_within_6A": n_within_6,
        })
        print(
            f"  [OK] {pdb_id} ({gene} ch.{best_chain}, {len(target_chains)} cognate): aligned={len(best_map)} CA ({best_ident*100:.1f}% id), "
            f"Kabsch RMSD={rmsd:.3f} A | func_atoms={total_func_atoms} ({', '.join(func_sources)}) | <=6A={n_within_6}",
            flush=True,
        )

    all_3d = pd.concat([gene_res_rows[g] for g in panel["gene"]], ignore_index=True)
    all_3d.to_csv(PROC_DIR / "per_residue_3d_features.csv", index=False)
    pd.DataFrame(sup_rows).to_csv(TABLES_DIR / "structural_superposition_summary.csv", index=False)

    # ==========================================================================
    # H3 Quantitative Structural Traps Audit
    # ==========================================================================
    clin = pd.read_csv(PROC_DIR / "clinvar_5gene_missense_canonical.csv")
    merged = clin.merge(all_3d, on=["gene", "aa_pos"], how="left")

    trap_rows: List[Dict[str, object]] = []
    for gene in panel["gene"]:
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

    # Print GRIN2B Transmembrane Lipid-Bilayer Burial Paradox check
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
