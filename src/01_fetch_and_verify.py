#!/usr/bin/env python3
"""
Stage 01: Data Acquisition, SHA-256 Verification & Chapter 1 Three-Layer Coordinate Forensics.

Covers the 5-gene multi-archetype clinical panel:
  - TP53   (P04637, 393 aa)   — DNA-binding Zn2+ tetrameric transcription factor (wwPDB: 1TUP)
  - PTEN   (P60484, 403 aa)   — Dual-specificity phosphatase with P-loop active site (wwPDB: 1D5R)
  - BRCA1  (P38398, 1863 aa)  — Scaffold with ~80% IDR + RING/BRCT domains (wwPDB: 1JM7, 1T29)
  - GRIN2B (Q13224, 1484 aa)  — Transmembrane NMDA receptor ion channel subunit (wwPDB: 7EU8)
  - MSH2   (P43246, 934 aa)   — MutS-alpha ATPase DNA mismatch repair clamp (wwPDB: 2O8B)

Outputs:
  - data/raw/download_manifest.json
  - data/raw/orthologs_{GENE}.fasta & data/raw/with_paralogs_{GENE}.fasta
  - data/raw/tp53_family_phylo_panel.fasta
  - data/processed/gene_panel_manifest.csv
  - data/processed/uniprot_domain_features.csv
  - data/processed/clinvar_5gene_missense_canonical.csv
  - results/tables/ch1_coordinate_forensics_summary.csv
  - results/audits/01_coordinate_forensics/coordinate_forensics_report.json
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests
from Bio.Align import PairwiseAligner, substitution_matrices

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw"
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
AUDIT_DIR = REPO_ROOT / "results" / "audits" / "01_coordinate_forensics"
CONFIG_PATH = REPO_ROOT / "config" / "panel_config.json"
LOCK_PATH = REPO_ROOT / "config" / "dataset_manifest.lock.json"

HEADERS = {"User-Agent": "protein-vus-phylo-3d-mapper/2.0 (bioinformatics portfolio)"}

GENETIC_CODE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O",
}

GENE_PANEL: List[Dict[str, Any]] = [
    {
        "gene": "TP53",
        "archetype": "DNA-binding Zn2+ TF",
        "disease_area": "Oncology (Li-Fraumeni / Somatic)",
        "uniprot": "P04637",
        "refseq_mrna": "NM_000546.6",
        "refseq_prot": "NP_000537.3",
        "enst": "ENST00000269305",
        "chrom": "17",
        "expected_len": 393,
        "pdb_ids": ["1TUP"],
        "paralogs": [("TP63", "Q9H3D4"), ("TP73", "O15350")],
        "ortholog_query_gene": "TP53",
        "ortholog_alt_genes": ["Tp53", "tp53"],
    },
    {
        "gene": "PTEN",
        "archetype": "Phosphatase (P-loop active site)",
        "disease_area": "Oncology / Cowden Syndrome",
        "uniprot": "P60484",
        "refseq_mrna": "NM_000314.8",
        "refseq_prot": "NP_000305.3",
        "enst": "ENST00000371953",
        "chrom": "10",
        "expected_len": 403,
        "pdb_ids": ["1D5R"],
        "paralogs": [("TPTE", "P56180"), ("TPTE2", "Q6XPS3")],
        "ortholog_query_gene": "PTEN",
        "ortholog_alt_genes": ["Pten", "pten"],
    },
    {
        "gene": "BRCA1",
        "archetype": "IDR-rich Scaffold (RING/BRCT)",
        "disease_area": "Hereditary Breast/Ovarian Cancer",
        "uniprot": "P38398",
        "refseq_mrna": "NM_007294.4",
        "refseq_prot": "NP_009225.1",
        "enst": "ENST00000357654",
        "chrom": "17",
        "expected_len": 1863,
        "pdb_ids": ["1JM7", "1T29"],
        "paralogs": [("BARD1", "Q99728")],
        "ortholog_query_gene": "BRCA1",
        "ortholog_alt_genes": ["Brca1", "brca1"],
    },
    {
        "gene": "GRIN2B",
        "archetype": "Transmembrane Ion Channel (NMDA)",
        "disease_area": "Neurogenetics (Epilepsy / NDD)",
        "uniprot": "Q13224",
        "refseq_mrna": "NM_000834.5",
        "refseq_prot": "NP_000825.2",
        "enst": "ENST00000609686",
        "chrom": "12",
        "expected_len": 1484,
        "pdb_ids": ["7EU8"],
        "paralogs": [("GRIN2A", "Q12879"), ("GRIN2C", "Q14957"), ("GRIN2D", "O15399")],
        "ortholog_query_gene": "GRIN2B",
        "ortholog_alt_genes": ["Grin2b", "grin2b"],
    },
    {
        "gene": "MSH2",
        "archetype": "ATPase Repair Clamp (MutS-alpha)",
        "disease_area": "Lynch Syndrome / MMR",
        "uniprot": "P43246",
        "refseq_mrna": "NM_000251.3",
        "refseq_prot": "NP_000242.1",
        "enst": "ENST00000233146",
        "chrom": "2",
        "expected_len": 934,
        "pdb_ids": ["2O8B"],
        "paralogs": [("MSH6", "P52701"), ("MSH3", "P20585")],
        "ortholog_query_gene": "MSH2",
        "ortholog_alt_genes": ["Msh2", "msh2"],
    },
]

VERTEBRATE_TAXON_ORDER = [
    (9606, "Homo_sapiens"),
    (9598, "Pan_troglodytes"),
    (9544, "Macaca_mulatta"),
    (9913, "Bos_taurus"),
    (9615, "Canis_lupus_familiaris"),
    (9823, "Sus_scrofa"),
    (9796, "Equus_caballus"),
    (9986, "Oryctolagus_cuniculus"),
    (10090, "Mus_musculus"),
    (10116, "Rattus_norvegicus"),
    (10141, "Cavia_porcellus"),
    (13616, "Monodelphis_domestica"),
    (9258, "Ornithorhynchus_anatinus"),
    (9031, "Gallus_gallus"),
    (9103, "Meleagris_gallopavo"),
    (59729, "Taeniopygia_guttata"),
    (28377, "Anolis_carolinensis"),
    (8364, "Xenopus_tropicalis"),
    (8355, "Xenopus_laevis"),
    (7955, "Danio_rerio"),
    (8030, "Salmo_salar"),
    (31033, "Takifugu_rubripes"),
    (8090, "Oryzias_latipes"),
    (7994, "Astyanax_mexicanus"),
    (7868, "Callorhinchus_milii"),
]

DISTANT_OUTGROUP_ACC = "Q9N6D8"  # Drosophila melanogaster p53
CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def revcomp(seq: str) -> str:
    return seq.translate(COMP_TABLE)[::-1]


def translate_cds(cds: str) -> str:
    cds = cds.upper()
    aa = []
    for i in range(0, len(cds) - 2, 3):
        codon = cds[i : i + 3]
        aa.append(GENETIC_CODE.get(codon, "X"))
    return "".join(aa)


def http_get_with_retry(
    url: str,
    *,
    params: Optional[Dict[str, Any]] = None,
    headers: Optional[Dict[str, str]] = None,
    timeout: int = 45,
    retries: int = 4,
    stream: bool = False,
) -> requests.Response:
    hdrs = dict(HEADERS)
    if headers:
        hdrs.update(headers)
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            r = requests.get(url, params=params, headers=hdrs, timeout=timeout, stream=stream)
            if r.status_code == 429:
                wait = 2.0 * attempt
                time.sleep(wait)
                continue
            r.raise_for_status()
            return r
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * attempt)
    raise RuntimeError(f"Failed GET {url} after {retries} attempts: {last_err}")


def download_file(url: str, dest: Path, verify_only: bool = False) -> Dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists() or dest.stat().st_size == 0:
        if verify_only:
            raise FileNotFoundError(f"Missing required raw file in --verify-only mode: {dest}")
        print(f"  [DL] {dest.name} <- {url}", flush=True)
        r = http_get_with_retry(url, timeout=90, stream=True)
        tmp = dest.with_suffix(dest.suffix + ".part")
        with tmp.open("wb") as f:
            for chunk in r.iter_content(chunk_size=1 << 16):
                if chunk:
                    f.write(chunk)
        r.close()
        tmp.replace(dest)
    size_bytes = dest.stat().st_size
    digest = sha256_file(dest)
    return {
        "name": dest.name,
        "rel_path": str(dest.relative_to(REPO_ROOT)).replace("\\", "/"),
        "url": url,
        "size_bytes": size_bytes,
        "sha256": digest,
        "status": "verified",
    }


def fetch_json_cached(url: str, dest: Path, headers: Optional[Dict[str, str]] = None, verify_only: bool = False) -> Tuple[Any, Dict[str, Any]]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists() or dest.stat().st_size == 0:
        if verify_only:
            raise FileNotFoundError(f"Missing required JSON cache: {dest}")
        print(f"  [API] {dest.name}", flush=True)
        r = http_get_with_retry(url, headers=headers, timeout=60)
        dest.write_text(r.text, encoding="utf-8")
    data = json.loads(dest.read_text(encoding="utf-8"))
    meta = {
        "name": dest.name,
        "rel_path": str(dest.relative_to(REPO_ROOT)).replace("\\", "/"),
        "url": url,
        "size_bytes": dest.stat().st_size,
        "sha256": sha256_file(dest),
        "status": "verified",
    }
    return data, meta


def locate_clinvar_vcf(verify_only: bool = False) -> Tuple[Path, str]:
    env_path = os.environ.get("CLINVAR_VCF_PATH", "").strip()
    candidates = []
    if env_path:
        candidates.append((Path(env_path), "CLINVAR_VCF_PATH"))
    candidates.append((RAW_DIR / "clinvar.vcf.gz", "local_data_raw"))
    sibling = REPO_ROOT.parent / "clinical-variant-pseudogene-audit" / "data" / "raw" / "clinvar.vcf.gz"
    candidates.append((sibling, "sibling_project2_cache"))
    for p, src in candidates:
        if p.exists() and p.stat().st_size > 10_000_000:
            return p, src
    if verify_only:
        raise FileNotFoundError("clinvar.vcf.gz not found locally or in sibling cache.")
    dest = RAW_DIR / "clinvar.vcf.gz"
    download_file(CLINVAR_URL, dest, verify_only=False)
    return dest, "downloaded_ncbi_ftp"


def parse_pdb_seq_ca(pdb_path: Path) -> str:
    seen: Dict[int, str] = {}
    with pdb_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
                resname = line[17:20].strip()
                resseq = int(line[22:26].strip())
                if resseq not in seen:
                    seen[resseq] = AA3_TO_1.get(resname, "X")
    return "".join(seen[k] for k in sorted(seen))


def sanitize_label(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s).strip("_")


def write_fasta(records: List[Tuple[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        for header, seq in records:
            f.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")


def fetch_uniprot_orthologs(
    gene: str,
    human_acc: str,
    human_len: int,
    alt_names: List[str],
    verify_only: bool = False,
) -> List[Dict[str, Any]]:
    cache = RAW_DIR / f"uniprot_orthologs_raw_{gene}.json"
    if not cache.exists():
        if verify_only:
            raise FileNotFoundError(f"Missing ortholog cache: {cache}")
        # Query reviewed vertebrate orthologs first, supplement with reference proteome unreviewed if sparse
        valid_gene_terms = " OR ".join(f"gene_exact:{g}" for g in [gene] + alt_names)
        url = "https://rest.uniprot.org/uniprotkb/search"
        collected: Dict[str, Dict[str, Any]] = {}

        for query in [
            f"({valid_gene_terms}) AND taxonomy_id:7742 AND reviewed:true AND fragment:false",
            f"({valid_gene_terms}) AND taxonomy_id:7742 AND fragment:false AND (keyword:KW-1185 OR reviewed:true)",
        ]:
            params = {
                "query": query,
                "format": "json",
                "size": "150",
                "fields": "accession,id,gene_primary,organism_name,organism_id,reviewed,length,sequence,protein_name",
            }
            r = http_get_with_retry(url, params=params, timeout=60)
            results = r.json().get("results", [])
            for entry in results:
                acc = entry["primaryAccession"]
                if acc not in collected:
                    collected[acc] = entry
            if len(collected) >= 45:
                break

        cache.write_text(json.dumps(list(collected.values()), indent=2), encoding="utf-8")

    entries = json.loads(cache.read_text(encoding="utf-8"))
    tax_rank = {tid: idx for idx, (tid, _) in enumerate(VERTEBRATE_TAXON_ORDER)}
    target_names_lower = {g.lower() for g in [gene] + alt_names}

    # Filter & pick best canonical sequence per species (prefer reviewed, closest length to human)
    by_tax: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
    for e in entries:
        acc = e["primaryAccession"]
        org = e.get("organism", {})
        tid = int(org.get("taxonId", -1))
        if tid <= 0:
            continue
        if acc == human_acc:
            by_tax[tid].append(e)
            continue
        genes_list = e.get("genes", [])
        gname = ""
        if genes_list:
            gname = str(genes_list[0].get("geneName", {}).get("value", ""))
        # Strict gene name guard to prevent paralog leakage
        if gname.lower() not in target_names_lower:
            continue
        seq = e.get("sequence", {}).get("value", "")
        slen = len(seq)
        # QC gates from Chapter 1 & Module S5: >= 50% human length, <= 160%, < 5% ambiguous X
        if slen < int(0.50 * human_len) or slen > int(1.60 * human_len):
            continue
        x_frac = seq.upper().count("X") / max(slen, 1)
        if x_frac >= 0.05:
            continue
        by_tax[tid].append(e)

    selected: List[Dict[str, Any]] = []
    # Always put human canonical first
    human_entry = next((e for e in by_tax.get(9606, []) if e["primaryAccession"] == human_acc), None)
    if human_entry is None:
        raise RuntimeError(f"Human accession {human_acc} missing from ortholog cache for {gene}")
    selected.append(human_entry)

    # Prioritized vertebrate species first
    used_tids = {9606}
    for tid, _ in VERTEBRATE_TAXON_ORDER:
        if tid == 9606 or tid not in by_tax:
            continue
        cands = by_tax[tid]
        cands.sort(
            key=lambda x: (
                0 if "Swiss-Prot" in x.get("entryType", "") else 1,
                abs(len(x["sequence"]["value"]) - human_len),
            )
        )
        selected.append(cands[0])
        used_tids.add(tid)
        if len(selected) >= 16:
            break

    # If fewer than 12 species, backfill from other reviewed vertebrates in cache
    if len(selected) < 12:
        extras = []
        for tid, cands in by_tax.items():
            if tid in used_tids:
                continue
            cands.sort(
                key=lambda x: (
                    0 if "Swiss-Prot" in x.get("entryType", "") else 1,
                    abs(len(x["sequence"]["value"]) - human_len),
                )
            )
            extras.append((tid, cands[0]))
        extras.sort(
            key=lambda pair: (
                0 if "Swiss-Prot" in pair[1].get("entryType", "") else 1,
                tax_rank.get(pair[0], 999),
                abs(len(pair[1]["sequence"]["value"]) - human_len),
            )
        )
        for tid, cand in extras:
            selected.append(cand)
            used_tids.add(tid)
            if len(selected) >= 15:
                break

    return selected


def fetch_tp53_family_vertebrate(paralog_symbol: str, human_acc: str, human_len: int, species_tids: List[int]) -> List[Dict[str, Any]]:
    cache = RAW_DIR / f"uniprot_phylo_{paralog_symbol}.json"
    if not cache.exists():
        url = "https://rest.uniprot.org/uniprotkb/search"
        params = {
            "query": f"(gene_exact:{paralog_symbol} OR gene_exact:{paralog_symbol.capitalize()}) AND taxonomy_id:7742 AND fragment:false",
            "format": "json",
            "size": "120",
            "fields": "accession,id,gene_primary,organism_name,organism_id,reviewed,length,sequence,protein_name",
        }
        r = http_get_with_retry(url, params=params, timeout=60)
        cache.write_text(r.text, encoding="utf-8")

    raw_obj = json.loads(cache.read_text(encoding="utf-8"))
    entries = raw_obj.get("results", []) if isinstance(raw_obj, dict) else raw_obj
    by_tax: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
    for e in entries:
        tid = int(e.get("organism", {}).get("taxonId", -1))
        genes_list = e.get("genes", [])
        gname = str(genes_list[0].get("geneName", {}).get("value", "")) if genes_list else ""
        if e["primaryAccession"] != human_acc and gname.lower() != paralog_symbol.lower():
            continue
        seq = e.get("sequence", {}).get("value", "")
        if len(seq) < int(0.50 * human_len) or len(seq) > int(1.50 * human_len):
            continue
        if seq.upper().count("X") / max(len(seq), 1) >= 0.05:
            continue
        by_tax[tid].append(e)

    picked: List[Dict[str, Any]] = []
    for tid in species_tids:
        if tid not in by_tax:
            continue
        cands = by_tax[tid]
        cands.sort(
            key=lambda x: (
                0 if x["primaryAccession"] == human_acc else 1,
                0 if "Swiss-Prot" in x.get("entryType", "") else 1,
                abs(len(x["sequence"]["value"]) - human_len),
            )
        )
        picked.append(cands[0])
    return picked


def fetch_proximal_chordate_p53() -> Optional[Dict[str, Any]]:
    cache = RAW_DIR / "uniprot_chordate_outgroup_p53.json"
    if not cache.exists():
        url = "https://rest.uniprot.org/uniprotkb/search"
        # Branchiostoma (7737/7739) or Ciona (7718/7719) p53/p63/p73 homolog (proximal invertebrate chordate outgroup)
        params = {
            "query": "(taxonomy_id:7718 OR taxonomy_id:7737) AND (gene:p53 OR protein_name:p53 OR protein_name:\"tumor protein p53\" OR protein_name:\"tumor protein p63\") AND fragment:false",
            "format": "json",
            "size": "40",
            "fields": "accession,id,gene_primary,organism_name,organism_id,reviewed,length,sequence,protein_name",
        }
        r = http_get_with_retry(url, params=params, timeout=60)
        cache.write_text(r.text, encoding="utf-8")

    entries = json.loads(cache.read_text(encoding="utf-8")).get("results", [])
    # Prefer reviewed or clean full-length 350-650 aa chordate p53/p63/p73 homolog
    cands = []
    for e in entries:
        seq = e.get("sequence", {}).get("value", "")
        if 300 <= len(seq) <= 750 and seq.upper().count("X") / len(seq) < 0.03:
            cands.append(e)
    if not cands:
        return None
    cands.sort(
        key=lambda x: (
            0 if "Swiss-Prot" in x.get("entryType", "") else 1,
            0 if "Ciona" in x.get("organism", {}).get("scientificName", "") else 1,
            abs(len(x["sequence"]["value"]) - 450),
        )
    )
    return cands[0]


def build_cds_coordinate_map(ens_tx: Dict[str, Any], cds_seq: str) -> Dict[int, Dict[str, Any]]:
    """
    Build exact genomic coordinate (1-based GRCh38) -> (cds_pos_1based, codon_idx, codon_frame, strand, ref_base_cds)
    using Ensembl MANE Select exons and Translation start/end boundaries.
    """
    strand = int(ens_tx["strand"])
    tr = ens_tx["Translation"]
    t_start = int(tr["start"])  # genomic 1-based inclusive
    t_end = int(tr["end"])      # genomic 1-based inclusive

    exons = sorted(ens_tx["Exon"], key=lambda e: int(e["start"]))
    coding_segments: List[Tuple[int, int]] = []
    for ex in exons:
        es, ee = int(ex["start"]), int(ex["end"])
        os_ = max(es, t_start)
        oe_ = min(ee, t_end)
        if os_ <= oe_:
            coding_segments.append((os_, oe_))

    if strand == -1:
        coding_segments = list(reversed(coding_segments))

    gpos_list: List[int] = []
    for seg_s, seg_e in coding_segments:
        if strand == 1:
            gpos_list.extend(range(seg_s, seg_e + 1))
        else:
            gpos_list.extend(range(seg_e, seg_s - 1, -1))

    if len(gpos_list) != len(cds_seq):
        raise ValueError(f"CDS length mismatch for {ens_tx['id']}: exons={len(gpos_list)} vs fasta={len(cds_seq)}")

    cds_map: Dict[int, Dict[str, Any]] = {}
    for idx0, gpos in enumerate(gpos_list):
        codon_idx0 = idx0 // 3
        frame = idx0 % 3
        ref_codon = cds_seq[codon_idx0 * 3 : codon_idx0 * 3 + 3].upper()
        cds_map[gpos] = {
            "cds_pos": idx0 + 1,
            "aa_pos": codon_idx0 + 1,
            "frame": frame,
            "strand": strand,
            "ref_codon": ref_codon,
            "ref_base_cds": cds_seq[idx0].upper(),
            "ref_base_genomic": cds_seq[idx0].upper() if strand == 1 else revcomp(cds_seq[idx0].upper()),
        }
    return cds_map


def extract_info_field(info: str, key: str) -> str:
    if info.startswith(key + "="):
        val = info[len(key) + 1 :]
    else:
        tok = ";" + key + "="
        idx = info.find(tok)
        if idx == -1:
            return ""
        val = info[idx + len(tok) :]
    end = val.find(";")
    return val[:end] if end != -1 else val


def classify_clnsig(raw: str) -> str:
    if not raw:
        return "Other"
    if "Conflicting" in raw:
        return "Conflicting"
    if (raw.startswith("Pathogenic") or raw.startswith("Likely_pathogenic")) and "Benign" not in raw:
        return "Pathogenic_LP"
    if "Uncertain_significance" in raw:
        return "VUS"
    if raw.startswith("Benign") or raw.startswith("Likely_benign"):
        return "Benign_LB"
    return "Other"


def rev_stars(raw: str) -> int:
    if "practice_guideline" in raw:
        return 4
    if "reviewed_by_expert_panel" in raw:
        return 3
    if "multiple_submitters,_no_conflicts" in raw:
        return 2
    if "single_submitter" in raw or "conflicting" in raw:
        return 1
    return 0


def load_panel_config(config_path: Path) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    primary = []
    for item in cfg["primary_panel"]:
        entry = dict(item)
        entry["cohort_role"] = "primary"
        entry["paralogs"] = [tuple(p) for p in entry.get("paralogs", [])]
        primary.append(entry)
    external = []
    for item in cfg.get("external_validation_panel", []):
        entry = dict(item)
        entry["cohort_role"] = "external_validation"
        entry["paralogs"] = [tuple(p) for p in entry.get("paralogs", [])]
        external.append(entry)
    return primary, external


def make_identity_aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    return aligner


def sanitize_aa_for_blosum(seq: str) -> str:
    valid = set("ARNDCQEGHILKMFPSTWYVBZX*")
    return "".join(c if c in valid else "X" for c in seq.upper())


def pairwise_seq_identity(seq_a: str, seq_b: str, aligner: PairwiseAligner) -> float:
    sa = sanitize_aa_for_blosum(seq_a)
    sb = sanitize_aa_for_blosum(seq_b)
    if not sa or not sb:
        return 0.0
    aln = aligner.align(sa, sb)[0]
    matches = 0
    for (a_s, a_e), (b_s, b_e) in zip(aln.aligned[0], aln.aligned[1]):
        for i, j in zip(range(a_s, a_e), range(b_s, b_e)):
            if sa[i] == sb[j]:
                matches += 1
    return matches / max(min(len(sa), len(sb)), 1)


def fetch_ensembl_compara_ortholog_species(
    gene: str,
    ensg: str,
    verify_only: bool = False,
) -> Tuple[set[str], str, Optional[Dict[str, Any]]]:
    """Fetch and cache Ensembl Compara ortholog species names for independent orthology verification."""
    cache = RAW_DIR / f"ensembl_compara_{gene}.json"
    url = f"https://rest.ensembl.org/homology/id/human/{ensg}?type=orthologues&format=condensed"
    if not cache.exists() or cache.stat().st_size == 0:
        if verify_only:
            return set(), "unavailable_verify_only", None
        try:
            print(f"  [API] ensembl_compara_{gene}.json", flush=True)
            r = http_get_with_retry(url, headers={"Content-Type": "application/json"}, timeout=45, retries=2)
            cache.write_text(r.text, encoding="utf-8")
        except Exception as exc:
            print(f"  [WARN] Ensembl Compara unavailable for {gene} ({ensg}): {exc}", flush=True)
            return set(), "api_unavailable", None
    try:
        payload = json.loads(cache.read_text(encoding="utf-8"))
        homologies = payload.get("data", [{}])[0].get("homologies", [])
        species_set = {
            str(h.get("species") or (h.get("target", {}) or {}).get("species") or "").lower().replace("_", " ").strip()
            for h in homologies
            if h.get("species") or (h.get("target", {}) or {}).get("species")
        }
        meta = {
            "name": cache.name,
            "rel_path": str(cache.relative_to(REPO_ROOT)).replace("\\", "/"),
            "url": url,
            "size_bytes": cache.stat().st_size,
            "sha256": sha256_file(cache),
            "status": "verified",
        }
        return species_set, "compara_cached", meta
    except Exception as exc:
        print(f"  [WARN] Could not parse Ensembl Compara cache for {gene}: {exc}", flush=True)
        return set(), "parse_error", None


def audit_and_filter_orthologs(
    gene: str,
    human_acc: str,
    human_seq: str,
    orth_entries: List[Dict[str, Any]],
    paralog_seqs: List[Tuple[str, str]],
    compara_species: set[str],
    compara_status: str,
    aligner: PairwiseAligner,
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """Verify orthology provenance (Swiss-Prot/TrEMBL, Ensembl Compara, Paralog-Margin Guard)."""
    kept: List[Dict[str, Any]] = []
    n_sp = 0
    n_tr = 0
    n_compara_confirmed = 0
    n_non_human = 0
    n_paralog_margin_pass = 0
    n_paralog_margin_excluded = 0
    min_margin: Optional[float] = None
    max_par_id_seen: Optional[float] = None
    min_target_id_seen: Optional[float] = None

    for oe in orth_entries:
        acc = oe["primaryAccession"]
        org_sci = str(oe.get("organism", {}).get("scientificName", "")).lower().strip()
        et = str(oe.get("entryType", ""))
        seq = str(oe.get("sequence", {}).get("value", ""))
        is_sp = "Swiss-Prot" in et

        if acc == human_acc:
            kept.append(oe)
            n_sp += int(is_sp)
            n_tr += int(not is_sp)
            continue

        n_non_human += 1
        # Check Ensembl Compara species match (exact or genus+species prefix)
        org_norm = org_sci.replace("_", " ")
        tokens = org_norm.split()
        org_binom = " ".join(tokens[:2]) if len(tokens) >= 2 else org_norm
        if org_norm in compara_species or org_binom in compara_species:
            n_compara_confirmed += 1

        # Paralog-Margin Guard: target identity must exceed max human out-paralog identity
        id_target = pairwise_seq_identity(seq, human_seq, aligner)
        if paralog_seqs:
            id_par_max = max(pairwise_seq_identity(seq, pseq, aligner) for _, pseq in paralog_seqs)
            margin = id_target - id_par_max
        else:
            id_par_max = float("nan")
            margin = 1.0

        min_target_id_seen = id_target if min_target_id_seen is None else min(min_target_id_seen, id_target)
        if not np.isnan(id_par_max):
            max_par_id_seen = id_par_max if max_par_id_seen is None else max(max_par_id_seen, id_par_max)
            min_margin = margin if min_margin is None else min(min_margin, margin)

        if margin <= 0.0:
            n_paralog_margin_excluded += 1
            print(f"    [EXCLUDE ORTHOLOG] {gene} {acc} ({org_sci}): paralog_margin={margin:+.3f} (target={id_target:.3f} <= paralog={id_par_max:.3f})", flush=True)
            continue

        n_paralog_margin_pass += 1
        n_sp += int(is_sp)
        n_tr += int(not is_sp)
        kept.append(oe)

    summary = {
        "gene": gene,
        "n_orthologs_kept": len(kept),
        "n_non_human_checked": n_non_human,
        "n_swissprot": n_sp,
        "n_trembl": n_tr,
        "pct_swissprot": round(100.0 * n_sp / max(len(kept), 1), 1),
        "compara_status": compara_status,
        "n_compara_species_available": len(compara_species),
        "n_compara_confirmed": n_compara_confirmed,
        "pct_compara_confirmed": round(100.0 * n_compara_confirmed / max(n_non_human, 1), 1) if compara_species else float("nan"),
        "n_paralog_margin_pass": n_paralog_margin_pass,
        "n_paralog_margin_excluded": n_paralog_margin_excluded,
        "min_target_identity": round(float(min_target_id_seen), 4) if min_target_id_seen is not None else float("nan"),
        "max_paralog_identity": round(float(max_par_id_seen), 4) if max_par_id_seen is not None else float("nan"),
        "min_paralog_margin": round(float(min_margin), 4) if min_margin is not None else float("nan"),
    }
    return kept, summary


def verify_against_lockfile(manifest_files: List[Dict[str, Any]], lock_path: Path) -> None:
    if not lock_path.exists():
        raise FileNotFoundError(f"Lockfile missing in --verify-only mode: {lock_path}")
    lock_data = json.loads(lock_path.read_text(encoding="utf-8"))
    locked = {f["name"]: f for f in lock_data.get("files", [])}
    errors: List[str] = []
    for entry in manifest_files:
        name = entry["name"]
        if name not in locked:
            errors.append(f"UNTRACKED: {name} not present in {lock_path.name}")
            continue
        exp = locked[name]
        if entry["sha256"] != exp["sha256"]:
            errors.append(f"SHA256_MISMATCH: {name} got={entry['sha256'][:16]} != lock={exp['sha256'][:16]}")
        if entry["size_bytes"] != exp["size_bytes"]:
            errors.append(f"SIZE_MISMATCH: {name} got={entry['size_bytes']} != lock={exp['size_bytes']}")
    if errors:
        raise RuntimeError(f"Dataset lockfile verification FAILED ({len(errors)} issue(s)):\n  - " + "\n  - ".join(errors))
    print(f"[LOCK VERIFIED] {len(manifest_files)}/{len(manifest_files)} raw files match {lock_path.name} SHA-256 and byte sizes.", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Stage 01: Fetch, verify, and audit primary + external validation panels.")
    parser.add_argument("--config", type=Path, default=CONFIG_PATH, help="Path to panel_config.json")
    parser.add_argument("--verify-only", action="store_true", help="Fail instead of downloading missing files and verify SHA-256 against lockfile.")
    parser.add_argument("--write-lock", action="store_true", help="Write/update config/dataset_manifest.lock.json with current verified SHA-256 digests.")
    args = parser.parse_args()

    for d in (RAW_DIR, PROC_DIR, TABLES_DIR, AUDIT_DIR):
        d.mkdir(parents=True, exist_ok=True)

    primary_panel, external_panel = load_panel_config(args.config)
    all_panel = primary_panel + external_panel
    aligner = make_identity_aligner()

    manifest_files: List[Dict[str, Any]] = []
    panel_rows: List[Dict[str, Any]] = []
    domain_rows: List[Dict[str, Any]] = []
    ortholog_audit_rows: List[Dict[str, Any]] = []

    print("[Stage 01] Locating ClinVar GRCh38 VCF...", flush=True)
    clinvar_path, clinvar_source = locate_clinvar_vcf(verify_only=args.verify_only)
    clinvar_sha = sha256_file(clinvar_path)
    clinvar_size = clinvar_path.stat().st_size
    print(f"  [ClinVar] {clinvar_path.name} ({clinvar_size/1e6:.1f} MB) via {clinvar_source} | sha256={clinvar_sha[:16]}...", flush=True)
    manifest_files.append({
        "name": clinvar_path.name,
        "rel_path": f"external:{clinvar_source}/{clinvar_path.name}",
        "url": CLINVAR_URL,
        "size_bytes": clinvar_size,
        "sha256": clinvar_sha,
        "status": "verified",
    })

    cds_maps: Dict[str, Dict[int, Dict[str, Any]]] = {}
    gene_chrom: Dict[str, str] = {}
    canonical_prot_seqs: Dict[str, str] = {}
    af_hg38_lookup: Dict[Tuple[str, int, str, str], Tuple[str, float, str]] = {}
    af_aa_lookup: Dict[Tuple[str, str], Tuple[float, str]] = {}
    paralog_records_by_gene: Dict[str, List[Tuple[str, str]]] = {}

    for item in all_panel:
        gene = item["gene"]
        acc = item["uniprot"]
        enst = item["enst"]
        cohort_role = item["cohort_role"]
        print(f"\n[Stage 01] Processing {gene} [{cohort_role}] ({acc} / {enst})...", flush=True)

        # 1. UniProtKB canonical JSON
        up_url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
        up_data, m = fetch_json_cached(up_url, RAW_DIR / f"uniprot_{acc}.json", verify_only=args.verify_only)
        manifest_files.append(m)
        up_seq = up_data["sequence"]["value"]
        canonical_prot_seqs[gene] = up_seq
        gene_chrom[gene] = item["chrom"]

        # Extract structural/functional domain features from UniProt
        keep_types = {"Domain", "Active site", "Binding site", "DNA binding", "Zinc finger", "Transmembrane", "Intramembrane", "Signal", "Motif", "Region", "Topological domain"}
        for feat in up_data.get("features", []):
            ft = feat.get("type", "")
            if ft not in keep_types:
                continue
            loc = feat.get("location", {})
            st = loc.get("start", {}).get("value")
            en = loc.get("end", {}).get("value")
            if st is None or en is None:
                continue
            desc = str(feat.get("description", ""))
            # Keep compact functional annotations
            if ft == "Region" and not any(k in desc.lower() for k in ("dna", "binding", "interaction", "transactivation", "disordered", "tetramer", "ring", "brct", "catalytic", "pore", "atp", "dimer", "linker", "clamp", "connector", "lever")):
                continue
            domain_rows.append({
                "gene": gene,
                "uniprot": acc,
                "feature_type": ft,
                "start": int(st),
                "end": int(en),
                "length": int(en) - int(st) + 1,
                "description": desc,
            })

        # 2. Ensembl MANE Select transcript + CDS sequence
        ens_tx_url = f"https://rest.ensembl.org/lookup/id/{enst}?expand=1"
        ens_tx, m = fetch_json_cached(
            ens_tx_url,
            RAW_DIR / f"ensembl_{enst}_lookup.json",
            headers={"Content-Type": "application/json"},
            verify_only=args.verify_only,
        )
        manifest_files.append(m)

        cds_url = f"https://rest.ensembl.org/sequence/id/{enst}?type=cds"
        cds_obj, m = fetch_json_cached(
            cds_url,
            RAW_DIR / f"ensembl_{enst}_cds.json",
            headers={"Content-Type": "application/json"},
            verify_only=args.verify_only,
        )
        manifest_files.append(m)
        cds_seq = cds_obj["seq"].upper()
        translated_full = translate_cds(cds_seq)
        has_atg = cds_seq.startswith("ATG")
        has_stop = translated_full.endswith("*")
        translated_no_stop = translated_full[:-1] if has_stop else translated_full
        cds_eq_uniprot = (translated_no_stop == up_seq)
        if not cds_eq_uniprot:
            raise RuntimeError(f"CRITICAL: MANE CDS translation != UniProt sequence for {gene}! len={len(translated_no_stop)} vs {len(up_seq)}")

        cds_maps[gene] = build_cds_coordinate_map(ens_tx, cds_seq)

        # 3. AlphaFold DB v6 metadata + PDB + PAE JSON + AlphaMissense CSVs
        af_meta, m = fetch_json_cached(
            f"https://alphafold.ebi.ac.uk/api/prediction/{acc}",
            RAW_DIR / f"alphafold_api_{acc}.json",
            verify_only=args.verify_only,
        )
        manifest_files.append(m)
        af_entry = af_meta[0]
        af_ver = af_entry.get("latestVersion", 6)

        pdb_dest = RAW_DIR / f"AF-{acc}-F1-model_v{af_ver}.pdb"
        pae_dest = RAW_DIR / f"AF-{acc}-F1-predicted_aligned_error_v{af_ver}.json"
        am_hg38_dest = RAW_DIR / f"AF-{acc}-F1-hg38.csv"
        am_aa_dest = RAW_DIR / f"AF-{acc}-F1-aa-substitutions.csv"

        manifest_files.append(download_file(af_entry["pdbUrl"], pdb_dest, verify_only=args.verify_only))
        manifest_files.append(download_file(af_entry["paeDocUrl"], pae_dest, verify_only=args.verify_only))
        manifest_files.append(download_file(af_entry["amAnnotationsHg38Url"], am_hg38_dest, verify_only=args.verify_only))
        manifest_files.append(download_file(af_entry["amAnnotationsUrl"], am_aa_dest, verify_only=args.verify_only))

        af_seq = parse_pdb_seq_ca(pdb_dest)
        af_eq_uniprot = (af_seq == up_seq)
        if not af_eq_uniprot:
            raise RuntimeError(f"CRITICAL: AlphaFold PDB sequence != UniProt sequence for {gene}! len={len(af_seq)} vs {len(up_seq)}")

        # Load AlphaMissense lookup tables
        with am_hg38_dest.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                ch = row["CHROM"].replace("chr", "")
                key = (ch, int(row["POS"]), row["REF"].upper(), row["ALT"].upper())
                af_hg38_lookup[key] = (row["protein_variant"], float(row["am_pathogenicity"]), row["am_class"])
        with am_aa_dest.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                af_aa_lookup[(gene, row["protein_variant"])] = (float(row["am_pathogenicity"]), row["am_class"])

        # 4. Experimental wwPDB structures (.cif.gz for large Cryo-EM 7EU8, .cif for all others to stay uniform & compact)
        for pdb_id in item["pdb_ids"]:
            cif_gz_url = f"https://files.rcsb.org/download/{pdb_id}.cif.gz"
            cif_gz_dest = RAW_DIR / f"{pdb_id}.cif.gz"
            manifest_files.append(download_file(cif_gz_url, cif_gz_dest, verify_only=args.verify_only))

        # 5. Human out-paralogs JSON & FASTA
        p_recs: List[Tuple[str, str]] = []
        for psym, pacc in item["paralogs"]:
            pdata, pm = fetch_json_cached(
                f"https://rest.uniprot.org/uniprotkb/{pacc}.json",
                RAW_DIR / f"uniprot_paralog_{psym}_{pacc}.json",
                verify_only=args.verify_only,
            )
            manifest_files.append(pm)
            p_recs.append((f"{psym}_HUMAN_{pacc}_PARALOG", pdata["sequence"]["value"]))
        paralog_records_by_gene[gene] = p_recs

        # 6. Curated vertebrate ortholog panel + provenance & paralog-margin verification
        orth_entries = fetch_uniprot_orthologs(gene, acc, len(up_seq), item["ortholog_alt_genes"], verify_only=args.verify_only)
        compara_species, compara_status, compara_meta = fetch_ensembl_compara_ortholog_species(
            gene, item["ensg"], verify_only=args.verify_only
        )
        if compara_meta is not None:
            manifest_files.append(compara_meta)
        p_raw_seqs = [(ps, json.loads((RAW_DIR / f"uniprot_paralog_{ps}_{pa}.json").read_text(encoding="utf-8"))["sequence"]["value"]) for ps, pa in item["paralogs"]]
        orth_entries_clean, orth_audit = audit_and_filter_orthologs(
            gene=gene,
            human_acc=acc,
            human_seq=up_seq,
            orth_entries=orth_entries,
            paralog_seqs=p_raw_seqs,
            compara_species=compara_species,
            compara_status=compara_status,
            aligner=aligner,
        )
        orth_audit["cohort_role"] = cohort_role
        ortholog_audit_rows.append(orth_audit)

        orth_recs: List[Tuple[str, str]] = []
        for oe in orth_entries_clean:
            oacc = oe["primaryAccession"]
            sci = sanitize_label(oe["organism"]["scientificName"])
            oseq = oe["sequence"]["value"]
            orth_recs.append((f"{gene}_{sci}_{oacc}", oseq))
        orth_fa = RAW_DIR / f"orthologs_{gene}.fasta"
        with_par_fa = RAW_DIR / f"with_paralogs_{gene}.fasta"
        if not args.verify_only or not orth_fa.exists():
            write_fasta(orth_recs, orth_fa)
        if not args.verify_only or not with_par_fa.exists():
            write_fasta(orth_recs + p_recs, with_par_fa)
        print(
            f"  [OK] {gene}: CDS={len(cds_seq)} nt, AA={len(up_seq)}, ATG={has_atg}, Stop={has_stop}, "
            f"CDS==UniProt==AFv{af_ver}: TRUE | Orthologs={len(orth_recs)} (SP={orth_audit['n_swissprot']}, "
            f"Compara={orth_audit['n_compara_confirmed']}, excluded_margin={orth_audit['n_paralog_margin_excluded']}) | Paralogs={len(p_recs)}",
            flush=True,
        )

        panel_rows.append({
            "gene": gene,
            "cohort_role": cohort_role,
            "archetype": item["archetype"],
            "disease_area": item["disease_area"],
            "uniprot": acc,
            "ensg": item["ensg"],
            "refseq_mrna": item["refseq_mrna"],
            "refseq_prot": item["refseq_prot"],
            "enst": enst,
            "chrom": item["chrom"],
            "strand": int(ens_tx["strand"]),
            "n_exons": len(ens_tx["Exon"]),
            "cds_nt_len": len(cds_seq),
            "protein_aa_len": len(up_seq),
            "has_atg_start": has_atg,
            "has_stop_codon": has_stop,
            "cds_eq_uniprot": cds_eq_uniprot,
            "alphafold_eq_uniprot": af_eq_uniprot,
            "alphafold_version": af_ver,
            "wwpdb_ids": ";".join(item["pdb_ids"]),
            "n_orthologs": len(orth_recs),
            "n_human_paralogs": len(p_recs),
            "paralog_genes": ";".join(ps for ps, _ in item["paralogs"]),
        })

    # 7. Distant outgroup Drosophila p53 (Q9N6D8) & multi-domain TP53/TP63/TP73 phylogeny panel
    dros_data, dm = fetch_json_cached(
        f"https://rest.uniprot.org/uniprotkb/{DISTANT_OUTGROUP_ACC}.json",
        RAW_DIR / f"uniprot_outgroup_Drosophila_{DISTANT_OUTGROUP_ACC}.json",
        verify_only=args.verify_only,
    )
    manifest_files.append(dm)

    phylo_tids = [9606, 9913, 9615, 10090, 10116, 9031, 8364, 7955]  # 8 vertebrate lineages spanning ~450 My
    phylo_recs: List[Tuple[str, str]] = []
    for sym, h_acc, h_len in [("TP53", "P04637", 393), ("TP63", "Q9H3D4", 680), ("TP73", "O15350", 636)]:
        entries = fetch_tp53_family_vertebrate(sym, h_acc, h_len, phylo_tids)
        for e in entries:
            sci = sanitize_label(e["organism"]["scientificName"])
            phylo_recs.append((f"{sym}_{sci}_{e['primaryAccession']}", e["sequence"]["value"]))

    prox_og = fetch_proximal_chordate_p53()
    if prox_og is not None:
        psci = sanitize_label(prox_og["organism"]["scientificName"])
        pacc = prox_og["primaryAccession"]
        prox_label = f"OUTGROUP_CHORDATE_{psci}_{pacc}"
        phylo_recs.append((prox_label, prox_og["sequence"]["value"]))
    else:
        prox_label = "NONE"

    dros_label = f"OUTGROUP_DISTANT_Drosophila_melanogaster_{DISTANT_OUTGROUP_ACC}"
    phylo_recs.append((dros_label, dros_data["sequence"]["value"]))
    write_fasta(phylo_recs, RAW_DIR / "tp53_family_phylo_panel.fasta")
    print(f"\n[Stage 01] Saved TP53/TP63/TP73 phylogeny panel: {len(phylo_recs)} sequences (proximal={prox_label})", flush=True)

    # 8. Stream ClinVar GRCh38 VCF and run Chapter 1 3-layer coordinate forensics
    print("\n[Stage 01] Streaming ClinVar VCF for primary + external missense extraction & coordinate audit...", flush=True)
    target_genes = {item["gene"] for item in all_panel}
    role_by_gene = {item["gene"]: item["cohort_role"] for item in all_panel}
    gene_variants: List[Dict[str, Any]] = []
    forensics_stats: Dict[str, Counter] = {g: Counter() for g in target_genes}
    total_vcf_records = 0

    with gzip.open(clinvar_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            total_vcf_records += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom = parts[0].replace("chr", "")
            info = parts[7]
            geneinfo = extract_info_field(info, "GENEINFO")
            if not geneinfo:
                continue
            tokens = [t.split(":", 1)[0] for t in geneinfo.split("|") if t]
            hit_genes = [g for g in tokens if g in target_genes]
            if not hit_genes:
                continue

            mc = extract_info_field(info, "MC")
            clnvc = extract_info_field(info, "CLNVC")
            clnsig_raw = extract_info_field(info, "CLNSIG")
            clnrev_raw = extract_info_field(info, "CLNREVSTAT")
            clndn = extract_info_field(info, "CLNDN")
            clnhgvs = extract_info_field(info, "CLNHGVS")
            var_id = parts[2]
            pos = int(parts[1])
            ref = parts[3].upper()
            alt = parts[4].upper()

            if "missense_variant" not in mc:
                continue

            for g in hit_genes:
                if chrom != gene_chrom[g]:
                    forensics_stats[g]["wrong_chrom"] += 1
                    continue
                forensics_stats[g]["clinvar_geneinfo_missense_total"] += 1
                is_multi_gene = len(tokens) > 1

                if clnvc != "single_nucleotide_variant" or len(ref) != 1 or len(alt) != 1:
                    forensics_stats[g]["non_snv_missense_excluded"] += 1
                    continue

                cmap = cds_maps[g].get(pos)
                if cmap is None:
                    # Variant marked missense_variant in GENEINFO/MC but falls OUTSIDE canonical MANE Select CDS
                    if is_multi_gene:
                        forensics_stats[g]["pitfall_overlapping_gene_outside_mane_cds"] += 1
                    else:
                        forensics_stats[g]["pitfall_alt_isoform_only_outside_mane_cds"] += 1
                    continue

                # Translate from first principles on MANE Select strand
                strand = cmap["strand"]
                ref_cds_obs = ref if strand == 1 else revcomp(ref)
                alt_cds_obs = alt if strand == 1 else revcomp(alt)
                if ref_cds_obs != cmap["ref_base_cds"]:
                    forensics_stats[g]["ref_base_mismatch"] += 1
                    continue

                ref_codon = cmap["ref_codon"]
                frame = cmap["frame"]
                alt_codon = ref_codon[:frame] + alt_cds_obs + ref_codon[frame + 1 :]
                ref_aa = GENETIC_CODE.get(ref_codon, "X")
                alt_aa = GENETIC_CODE.get(alt_codon, "X")
                aa_pos = cmap["aa_pos"]

                # Double-check ref_aa against UniProt canonical sequence
                if canonical_prot_seqs[g][aa_pos - 1] != ref_aa:
                    forensics_stats[g]["ref_aa_mismatch"] += 1
                    continue

                if alt_aa == ref_aa:
                    forensics_stats[g]["pitfall_synonymous_on_mane_select"] += 1
                    continue
                if alt_aa == "*":
                    forensics_stats[g]["pitfall_nonsense_on_mane_select"] += 1
                    continue

                pvar = f"{ref_aa}{aa_pos}{alt_aa}"
                forensics_stats[g]["canonical_mane_missense_mapped"] += 1

                # Cross-verify against AlphaFold hg38 table and aa-substitutions table
                am_hg38 = af_hg38_lookup.get((chrom, pos, ref, alt))
                am_aa = af_aa_lookup.get((g, pvar))
                if am_hg38 is not None:
                    if am_hg38[0] == pvar:
                        forensics_stats[g]["af_hg38_exact_match"] += 1
                    else:
                        forensics_stats[g]["af_hg38_discordant"] += 1
                if am_aa is not None:
                    am_score, am_cls = am_aa
                elif am_hg38 is not None:
                    am_score, am_cls = am_hg38[1], am_hg38[2]
                else:
                    am_score, am_cls = float("nan"), ""

                cat = classify_clnsig(clnsig_raw)
                stars = rev_stars(clnrev_raw)
                forensics_stats[g][f"cat_{cat}"] += 1

                gene_variants.append({
                    "variation_id": var_id,
                    "gene": g,
                    "cohort_role": role_by_gene[g],
                    "chrom": chrom,
                    "pos_grch38": pos,
                    "ref": ref,
                    "alt": alt,
                    "strand": strand,
                    "geneinfo": geneinfo,
                    "is_multi_gene": is_multi_gene,
                    "cds_pos": cmap["cds_pos"],
                    "ref_codon": ref_codon,
                    "alt_codon": alt_codon,
                    "aa_pos": aa_pos,
                    "ref_aa": ref_aa,
                    "alt_aa": alt_aa,
                    "protein_variant": pvar,
                    "clnsig_raw": clnsig_raw,
                    "clnsig_category": cat,
                    "review_status": clnrev_raw,
                    "review_stars": stars,
                    "disease": clndn.split("|")[0][:120] if clndn else "",
                    "clnhgvs": clnhgvs,
                    "af_hg38_match": (am_hg38[0] == pvar) if am_hg38 is not None else None,
                    "am_pathogenicity": am_score,
                    "am_class": am_cls,
                })

    # Deduplicate same (gene, pos_grch38, ref, alt) if ever repeated
    vdf_all = pd.DataFrame(gene_variants).drop_duplicates(subset=["gene", "pos_grch38", "ref", "alt"]).reset_index(drop=True)
    vdf = vdf_all[vdf_all["cohort_role"] == "primary"].reset_index(drop=True)
    vdf_ext = vdf_all[vdf_all["cohort_role"] == "external_validation"].reset_index(drop=True)
    vdf.to_csv(PROC_DIR / "clinvar_5gene_missense_canonical.csv", index=False)
    vdf_ext.to_csv(PROC_DIR / "clinvar_external_missense_canonical.csv", index=False)

    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(PROC_DIR / "gene_panel_manifest.csv", index=False)

    dom_df = pd.DataFrame(domain_rows)
    dom_df.to_csv(PROC_DIR / "uniprot_domain_features.csv", index=False)

    orth_df = pd.DataFrame(ortholog_audit_rows)
    orth_df.to_csv(TABLES_DIR / "ortholog_provenance_audit.csv", index=False)

    # Coordinate forensics summary table (primary 5 genes)
    f_rows = []
    f_rows_all = []
    for item in all_panel:
        g = item["gene"]
        c = forensics_stats[g]
        mapped = c["canonical_mane_missense_mapped"]
        af_m = c["af_hg38_exact_match"]
        af_d = c["af_hg38_discordant"]
        af_pct = round(100.0 * af_m / max(af_m + af_d, 1), 3)
        rec = {
            "gene": g,
            "cohort_role": item["cohort_role"],
            "clinvar_geneinfo_missense_total": c["clinvar_geneinfo_missense_total"],
            "canonical_mane_missense_mapped": mapped,
            "pitfall_overlapping_gene_outside_mane_cds": c["pitfall_overlapping_gene_outside_mane_cds"],
            "pitfall_alt_isoform_only_outside_mane_cds": c["pitfall_alt_isoform_only_outside_mane_cds"],
            "pitfall_synonymous_on_mane_select": c["pitfall_synonymous_on_mane_select"],
            "pitfall_nonsense_on_mane_select": c["pitfall_nonsense_on_mane_select"],
            "non_snv_missense_excluded": c["non_snv_missense_excluded"],
            "ref_base_mismatch": c["ref_base_mismatch"],
            "ref_aa_mismatch": c["ref_aa_mismatch"],
            "af_hg38_exact_match": af_m,
            "af_hg38_discordant": af_d,
            "af_hg38_concordance_pct": af_pct,
            "cat_Pathogenic_LP": c["cat_Pathogenic_LP"],
            "cat_Benign_LB": c["cat_Benign_LB"],
            "cat_VUS": c["cat_VUS"],
            "cat_Conflicting": c["cat_Conflicting"],
            "cat_Other": c["cat_Other"],
        }
        f_rows_all.append(rec)
        if item["cohort_role"] == "primary":
            f_rows.append(rec)
    f_df = pd.DataFrame(f_rows)
    f_df.to_csv(TABLES_DIR / "ch1_coordinate_forensics_summary.csv", index=False)
    f_df_ext = pd.DataFrame([r for r in f_rows_all if r["cohort_role"] == "external_validation"])
    f_df_ext.to_csv(TABLES_DIR / "external_coordinate_forensics_summary.csv", index=False)

    # Save manifests & optional lockfile write/verify
    manifest = {
        "schema_version": "2.0",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "clinvar_source": clinvar_source,
        "clinvar_total_records_streamed": total_vcf_records,
        "n_primary_genes": len(primary_panel),
        "n_external_genes": len(external_panel),
        "files": manifest_files,
    }
    (RAW_DIR / "download_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    if args.write_lock:
        LOCK_PATH.parent.mkdir(parents=True, exist_ok=True)
        lock_payload = {
            "schema_version": "2.0",
            "locked_utc": datetime.now(timezone.utc).isoformat(),
            "clinvar_total_records_streamed": total_vcf_records,
            "files": [
                {"name": f["name"], "rel_path": f["rel_path"], "size_bytes": f["size_bytes"], "sha256": f["sha256"]}
                for f in manifest_files
            ],
        }
        LOCK_PATH.write_text(json.dumps(lock_payload, indent=2), encoding="utf-8")
        print(f"[LOCK WRITTEN] {LOCK_PATH} ({len(manifest_files)} files locked).", flush=True)
    elif args.verify_only:
        verify_against_lockfile(manifest_files, LOCK_PATH)

    audit_payload = {
        "schema_version": "3.0",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "clinvar_total_records_streamed": total_vcf_records,
        "all_cds_eq_uniprot": bool(panel_df["cds_eq_uniprot"].all()),
        "all_alphafold_eq_uniprot": bool(panel_df["alphafold_eq_uniprot"].all()),
        "total_canonical_missense_mapped": int(f_df["canonical_mane_missense_mapped"].sum()),
        "total_plp": int(f_df["cat_Pathogenic_LP"].sum()),
        "total_blb": int(f_df["cat_Benign_LB"].sum()),
        "total_vus": int(f_df["cat_VUS"].sum()),
        "total_conflicting": int(f_df["cat_Conflicting"].sum()),
        "total_overlapping_gene_pitfall": int(f_df["pitfall_overlapping_gene_outside_mane_cds"].sum()),
        "total_alt_isoform_pitfall": int(f_df["pitfall_alt_isoform_only_outside_mane_cds"].sum()),
        "total_synonymous_on_mane": int(f_df["pitfall_synonymous_on_mane_select"].sum()),
        "total_nonsense_on_mane": int(f_df["pitfall_nonsense_on_mane_select"].sum()),
        "total_af_hg38_exact_match": int(f_df["af_hg38_exact_match"].sum()),
        "total_af_hg38_discordant": int(f_df["af_hg38_discordant"].sum()),
        "external_validation_mapped": int(f_df_ext["canonical_mane_missense_mapped"].sum()) if len(f_df_ext) else 0,
        "per_gene": f_rows,
        "external_per_gene": f_df_ext.to_dict(orient="records"),
    }
    (AUDIT_DIR / "coordinate_forensics_report.json").write_text(json.dumps(audit_payload, indent=2), encoding="utf-8")

    print("\n=== STAGE 01 COORDINATE FORENSICS SUMMARY (PRIMARY 5 GENES) ===")
    print(f_df[["gene", "canonical_mane_missense_mapped", "cat_Pathogenic_LP", "cat_Benign_LB", "cat_VUS", "pitfall_overlapping_gene_outside_mane_cds", "pitfall_alt_isoform_only_outside_mane_cds", "af_hg38_concordance_pct"]].to_string(index=False))
    if len(f_df_ext):
        print("\n=== STAGE 01 EXTERNAL VALIDATION PANEL (UNTOUCHED BY TRAINING) ===")
        print(f_df_ext[["gene", "canonical_mane_missense_mapped", "cat_Pathogenic_LP", "cat_Benign_LB", "cat_VUS", "af_hg38_concordance_pct"]].to_string(index=False))
    print(f"\n[DONE] Total ClinVar records streamed: {total_vcf_records:,} | Primary mapped: {len(vdf):,} | External mapped: {len(vdf_ext):,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
