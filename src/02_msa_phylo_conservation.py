#!/usr/bin/env python3
"""
Stage 02: MAFFT L-INS-i MSA, Paralog Contamination Audit (H1),
          IQ-TREE2 ML Site Rates, and TP53/TP63/TP73 LBA / Over-Trimming Stress-Test (H2).

Resolves MAFFT and IQ-TREE2 dynamically via BIO_TOOLS_DIR, LOCALAPPDATA/bio_tools, or PATH.
Uses fixed random seed 42 for IQ-TREE2 UFBoot/SH-aLRT reproducibility.

Outputs:
  - data/processed/msa_clean_{GENE}.fasta & msa_paralog_{GENE}.fasta
  - data/processed/per_residue_phylo_features.csv
  - data/processed/iqtree_tp53_family_*.treefile
  - results/tables/paralog_conservation_audit.csv
  - results/tables/phylo_trimming_lba_audit.csv
  - results/tables/iqtree_gene_models.csv
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw"
PROC_DIR = REPO_ROOT / "data" / "processed"
TABLES_DIR = REPO_ROOT / "results" / "tables"
RUN_MANIFEST_PATH = PROC_DIR / "tool_run_manifest.json"

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
LOG2_20 = math.log2(20.0)
SEED = 42

# Robinson / BLOSUM background amino acid frequencies for Jensen-Shannon divergence
BG_FREQ: Dict[str, float] = {
    "A": 0.078, "C": 0.019, "D": 0.053, "E": 0.063, "F": 0.039,
    "G": 0.072, "H": 0.023, "I": 0.053, "K": 0.059, "L": 0.091,
    "M": 0.023, "N": 0.043, "P": 0.052, "Q": 0.042, "R": 0.051,
    "S": 0.068, "T": 0.059, "V": 0.066, "W": 0.014, "Y": 0.032,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def make_cache_key(input_sha256: str, tool_version: str, cmd_args: List[str]) -> str:
    payload = json.dumps({"input_sha256": input_sha256, "tool_version": tool_version, "args": cmd_args}, sort_keys=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def load_run_manifest() -> Dict[str, Any]:
    if RUN_MANIFEST_PATH.exists():
        try:
            return json.loads(RUN_MANIFEST_PATH.read_text(encoding="utf-8"))
        except Exception:
            return {"schema_version": "2.0", "runs": {}}
    return {"schema_version": "2.0", "runs": {}}


def save_run_manifest(manifest: Dict[str, Any]) -> None:
    manifest["updated_utc"] = datetime.now(timezone.utc).isoformat()
    RUN_MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
    RUN_MANIFEST_PATH.write_text(json.dumps(manifest, indent=2), encoding="utf-8")


def get_tool_version(bin_path: Path, args: List[str]) -> str:
    try:
        cmd = ["cmd.exe", "/c", str(bin_path)] + args if bin_path.suffix.lower() == ".bat" else [str(bin_path)] + args
        res = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=20)
        txt = (res.stdout + "\n" + res.stderr).strip()
        for line in txt.splitlines():
            s = line.strip()
            if s and not s.lower().startswith("active code page"):
                return s[:160]
    except Exception:
        pass
    return "unknown"


def find_tool(candidates: List[str], glob_patterns: List[str]) -> Path:
    for c in candidates:
        found = shutil.which(c)
        if found:
            return Path(found)
    search_roots: List[Path] = []
    env_dir = os.environ.get("BIO_TOOLS_DIR", "").strip()
    if env_dir:
        search_roots.append(Path(env_dir))
    local_app = os.environ.get("LOCALAPPDATA", "").strip()
    if local_app:
        search_roots.append(Path(local_app) / "bio_tools")
    for root in search_roots:
        if root.exists():
            for pat in glob_patterns:
                matches = sorted(root.rglob(pat))
                if matches:
                    return matches[0]
    raise FileNotFoundError(
        f"Could not find executable matching {candidates} or {glob_patterns}. "
        f"Set BIO_TOOLS_DIR or add it to PATH."
    )


def run_mafft_linsi(
    mafft_bin: Path,
    input_fa: Path,
    output_fa: Path,
    tool_version: str,
    manifest: Dict[str, Any],
) -> str:
    input_sha = sha256_file(input_fa)
    base_args = ["--localpair", "--maxiterate", "1000", "--quiet"]
    cache_key = make_cache_key(input_sha, tool_version, base_args)
    run_id = f"mafft::{output_fa.name}"
    prev = manifest.get("runs", {}).get(run_id, {})
    if (
        output_fa.exists()
        and output_fa.stat().st_size > 100
        and prev.get("cache_key") == cache_key
    ):
        print(f"  [CACHE OK] {output_fa.name} (method={prev.get('method_used', 'L-INS-i')})", flush=True)
        return str(prev.get("method_used", "L-INS-i"))

    print(f"  [MAFFT L-INS-i] {input_fa.name} -> {output_fa.name}", flush=True)
    prefix = ["cmd.exe", "/c", str(mafft_bin)] if mafft_bin.suffix.lower() == ".bat" else [str(mafft_bin)]
    cmd = prefix + base_args + [str(input_fa)]
    method_used = "L-INS-i"
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or len(res.stdout.strip()) < 50:
        # Fallback to --auto for very long multi-domain proteins if L-INS-i exceeds memory/time
        print(f"  [MAFFT fallback --auto] rc={res.returncode}, stderr={res.stderr[:200]}", flush=True)
        method_used = "auto_fallback"
        cmd = prefix + ["--auto", "--quiet", str(input_fa)]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    output_fa.write_text(res.stdout, encoding="utf-8", newline="\n")
    manifest.setdefault("runs", {})[run_id] = {
        "tool": "MAFFT",
        "tool_version": tool_version,
        "method_used": method_used,
        "input_file": input_fa.name,
        "input_sha256": input_sha,
        "output_file": output_fa.name,
        "output_sha256": sha256_file(output_fa),
        "args": base_args if method_used == "L-INS-i" else ["--auto", "--quiet"],
        "cache_key": cache_key,
    }
    return method_used


def read_fasta(path: Path) -> List[Tuple[str, str]]:
    recs: List[Tuple[str, str]] = []
    hdr: Optional[str] = None
    chunks: List[str] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(chunks)))
                hdr = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s.upper())
    if hdr is not None:
        recs.append((hdr, "".join(chunks)))
    return recs


def write_fasta(recs: List[Tuple[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        for h, seq in recs:
            f.write(f">{h}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")


def shannon_entropy_bits(col: List[str]) -> Tuple[float, float, int]:
    n_tot = len(col)
    valid = [c for c in col if c in STANDARD_AA]
    n_valid = len(valid)
    gap_frac = 1.0 - (n_valid / max(n_tot, 1))
    if n_valid == 0:
        return LOG2_20, gap_frac, 0
    counts = Counter(valid)
    h = 0.0
    for cnt in counts.values():
        p = cnt / n_valid
        h -= p * math.log2(p)
    return float(h), float(gap_frac), n_valid


def js_divergence_score(col: List[str]) -> float:
    """Jensen-Shannon divergence from background AA frequencies (higher = more conserved)."""
    valid = [c for c in col if c in STANDARD_AA]
    if len(valid) < 2:
        return 0.0
    n = len(valid)
    counts = Counter(valid)
    p = {aa: counts.get(aa, 0) / n for aa in STANDARD_AA}
    r = {aa: 0.5 * (p[aa] + BG_FREQ[aa]) for aa in STANDARD_AA}
    d_pr = sum(p[aa] * math.log2(p[aa] / r[aa]) for aa in STANDARD_AA if p[aa] > 0)
    d_qr = sum(BG_FREQ[aa] * math.log2(BG_FREQ[aa] / r[aa]) for aa in STANDARD_AA if BG_FREQ[aa] > 0)
    return float(0.5 * (d_pr + d_qr))


def is_parsimony_informative(col: List[str]) -> bool:
    valid = [c for c in col if c in STANDARD_AA]
    counts = Counter(valid)
    ge2 = sum(1 for v in counts.values() if v >= 2)
    return ge2 >= 2


def is_constant_site(col: List[str]) -> bool:
    valid = [c for c in col if c in STANDARD_AA]
    return len(valid) >= 2 and len(set(valid)) == 1


def extract_human_anchored_metrics(msa_recs: List[Tuple[str, str]], human_acc: str) -> pd.DataFrame:
    human_seq = next((s for h, s in msa_recs if human_acc in h), None)
    if human_seq is None:
        raise ValueError(f"Human sequence {human_acc} not found in MSA.")
    n_seq = len(msa_recs)
    aln_len = len(human_seq)
    seqs = [s for _, s in msa_recs]

    rows = []
    aa_pos = 0
    for col_idx in range(aln_len):
        h_char = human_seq[col_idx]
        if h_char == "-":
            continue
        aa_pos += 1
        col = [s[col_idx] for s in seqs]
        h_bits, gap_frac, n_valid = shannon_entropy_bits(col)
        jsd = js_divergence_score(col)
        rows.append({
            "aa_pos": aa_pos,
            "human_aa": h_char,
            "msa_col_1based": col_idx + 1,
            "n_seqs": n_seq,
            "n_valid_aa": n_valid,
            "gap_frac": round(gap_frac, 5),
            "shannon_entropy": round(h_bits, 5),
            "conservation_norm": round(1.0 - (h_bits / LOG2_20), 5),
            "js_divergence": round(jsd, 5),
        })
    return pd.DataFrame(rows)


def clipkit_smart_gap_trim(msa_recs: List[Tuple[str, str]], min_gap_floor: float = 0.90) -> Tuple[List[Tuple[str, str]], List[int], Dict[str, int]]:
    """
    Transparent ClipKIT-style smart-gap trimming:
    - Computes gap fractions across columns and keeps columns below the dynamic gap threshold
      while explicitly retaining Parsimony-Informative (PI) and constant sites (prevents over-trimming).
    """
    n_seq = len(msa_recs)
    aln_len = len(msa_recs[0][1])
    gap_fracs = []
    pi_flags = []
    const_flags = []
    for j in range(aln_len):
        col = [s[j] for _, s in msa_recs]
        gf = sum(1 for c in col if c == "-") / n_seq
        gap_fracs.append(gf)
        pi_flags.append(is_parsimony_informative(col))
        const_flags.append(is_constant_site(col))

    # Dynamic threshold based on distribution of gappy columns (capped in [0.50, min_gap_floor])
    gappy_vals = sorted([g for g in gap_fracs if g > 0.0], reverse=True)
    if len(gappy_vals) >= 10:
        dyn_thresh = min(min_gap_floor, max(0.50, float(np.percentile(gappy_vals, 75))))
    else:
        dyn_thresh = min_gap_floor

    keep_cols: List[int] = []
    for j in range(aln_len):
        if pi_flags[j] or const_flags[j] or gap_fracs[j] <= dyn_thresh:
            keep_cols.append(j)

    trimmed = [(h, "".join(s[j] for j in keep_cols)) for h, s in msa_recs]
    stats = {
        "raw_cols": aln_len,
        "retained_cols": len(keep_cols),
        "raw_pi_sites": int(sum(pi_flags)),
        "retained_pi_sites": int(sum(pi_flags[j] for j in keep_cols)),
        "raw_const_sites": int(sum(const_flags)),
        "retained_const_sites": int(sum(const_flags[j] for j in keep_cols)),
    }
    return trimmed, keep_cols, stats


def aggressive_trim(msa_recs: List[Tuple[str, str]], max_gap_frac: float = 0.05) -> Tuple[List[Tuple[str, str]], List[int], Dict[str, int]]:
    """Over-trimming stress test: discard any column with >5% gaps (occupancy <95%)."""
    n_seq = len(msa_recs)
    aln_len = len(msa_recs[0][1])
    keep_cols: List[int] = []
    raw_pi = ret_pi = raw_c = ret_c = 0
    for j in range(aln_len):
        col = [s[j] for _, s in msa_recs]
        gf = sum(1 for c in col if c == "-") / n_seq
        pi = is_parsimony_informative(col)
        co = is_constant_site(col)
        raw_pi += int(pi)
        raw_c += int(co)
        if gf <= max_gap_frac:
            keep_cols.append(j)
            ret_pi += int(pi)
            ret_c += int(co)
    trimmed = [(h, "".join(s[j] for j in keep_cols)) for h, s in msa_recs]
    stats = {
        "raw_cols": aln_len,
        "retained_cols": len(keep_cols),
        "raw_pi_sites": raw_pi,
        "retained_pi_sites": ret_pi,
        "raw_const_sites": raw_c,
        "retained_const_sites": ret_c,
    }
    return trimmed, keep_cols, stats


def run_iqtree(
    iqtree_bin: Path,
    aln_path: Path,
    prefix: Path,
    model: str,
    tool_version: str,
    manifest: Dict[str, Any],
    with_rate: bool = False,
    with_boot: bool = False,
    mrate: Optional[str] = None,
) -> None:
    expected_out = Path(f"{prefix}.rate") if with_rate else Path(f"{prefix}.treefile")
    iq_log = Path(f"{prefix}.iqtree")
    args = ["-m", model, "-T", "AUTO", "-seed", str(SEED), "-redo"]
    if mrate:
        args.extend(["--mrate", mrate])
    if with_rate:
        args.append("--rate")
    if with_boot:
        args.extend(["-B", "1000", "-alrt", "1000", "-bnni"])

    input_sha = sha256_file(aln_path)
    cache_key = make_cache_key(input_sha, tool_version, args)
    run_id = f"iqtree::{prefix.name}"
    prev = manifest.get("runs", {}).get(run_id, {})

    rate_ok = True
    if with_rate and expected_out.exists():
        rate_ok = len(parse_iqtree_rates(expected_out)) > 0

    if expected_out.exists() and iq_log.exists() and rate_ok and prev.get("cache_key") == cache_key:
        print(f"  [CACHE OK] {prefix.name}", flush=True)
        return

    cmd = [str(iqtree_bin), "-s", str(aln_path)] + args + ["-pre", str(prefix)]
    print(f"  [IQ-TREE2] {' '.join(cmd[1:])}", flush=True)
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"IQ-TREE2 failed for {prefix.name}: {res.stderr[-800:]}\n{res.stdout[-800:]}")
    if with_rate and len(parse_iqtree_rates(expected_out)) == 0:
        raise RuntimeError(f"IQ-TREE2 produced zero site rates in {expected_out.name} (model={model}, mrate={mrate})")

    manifest.setdefault("runs", {})[run_id] = {
        "tool": "IQ-TREE2",
        "tool_version": tool_version,
        "input_file": aln_path.name,
        "input_sha256": input_sha,
        "output_file": expected_out.name,
        "output_sha256": sha256_file(expected_out),
        "args": args,
        "cache_key": cache_key,
    }


def parse_iqtree_model_and_stats(iqtree_report: Path) -> Dict[str, object]:
    txt = iqtree_report.read_text(encoding="utf-8", errors="replace")
    m_model = re.search(r"Best-fit model according to BIC:\s*(\S+)", txt)
    if not m_model:
        m_model = re.search(r"Model of substitution:\s*(\S+)", txt)
    m_len = re.search(r"Total tree length \(sum of branch lengths\):\s*([0-9.]+)", txt)
    m_ll = re.search(r"Log-likelihood of the tree:\s*(-?[0-9.]+)", txt)
    # IQ-TREE v2.4.0 uses "Number of parsimony informative sites: N"
    m_pi = re.search(r"Number of parsimony informative sites:\s*(\d+)", txt)
    if not m_pi:
        m_pi = re.search(r"(\d+)\s+parsimony[- ]informative sites", txt)
    return {
        "best_model_bic": m_model.group(1) if m_model else "NA",
        "total_tree_length": float(m_len.group(1)) if m_len else float("nan"),
        "log_likelihood": float(m_ll.group(1)) if m_ll else float("nan"),
        "iqtree_pi_sites": int(m_pi.group(1)) if m_pi else -1,
    }


def parse_iqtree_rates(rate_path: Path) -> Dict[int, float]:
    rates: Dict[int, float] = {}
    with rate_path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("Site"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                try:
                    site = int(parts[0])
                    rate = float(parts[1])
                    rates[site] = rate
                except ValueError:
                    continue
    return rates


def parse_newick_metrics(treefile: Path) -> Dict[str, object]:
    """Parse internal node SH-aLRT/UFBoot supports and terminal branch lengths from Newick."""
    nwk = treefile.read_text(encoding="utf-8").strip()
    # Extract internal node labels formatted as "SH-aLRT/UFBoot:branch_len"
    supports = re.findall(r"\)\s*([0-9.]+)/([0-9.]+)\s*:", nwk)
    sh_vals = [float(a) for a, _ in supports]
    uf_vals = [float(b) for _, b in supports]
    n_dual_strong = sum(1 for a, b in zip(sh_vals, uf_vals) if a >= 80.0 and b >= 95.0)
    n_discordant_uf_high = sum(1 for a, b in zip(sh_vals, uf_vals) if b >= 95.0 and a < 80.0)

    # Extract ONLY terminal taxon branch lengths (must be preceded by '(' or ',', never '/')
    tips = re.findall(r"[(,]\s*([A-Za-z0-9_.-]+):([0-9.eE+-]+)", nwk)
    tip_bl: Dict[str, float] = {}
    for name, bl in tips:
        tip_bl[name] = float(bl)

    og_dros_bl = max((v for k, v in tip_bl.items() if "Drosophila" in k), default=float("nan"))
    og_chord_bl = max((v for k, v in tip_bl.items() if "OUTGROUP_CHORDATE" in k), default=float("nan"))
    ing_bls = [v for k, v in tip_bl.items() if not k.startswith("OUTGROUP_")]
    return {
        "n_tips": len(tip_bl),
        "n_internal_labeled": len(supports),
        "mean_sh_alrt": round(float(np.mean(sh_vals)), 2) if sh_vals else float("nan"),
        "mean_ufboot": round(float(np.mean(uf_vals)), 2) if uf_vals else float("nan"),
        "n_dual_strong_nodes": n_dual_strong,
        "pct_dual_strong": round(100.0 * n_dual_strong / max(len(supports), 1), 1),
        "n_discordant_uf95_sh_lt80": n_discordant_uf_high,
        "median_ingroup_tip_bl": round(float(np.median(ing_bls)), 4) if ing_bls else float("nan"),
        "chordate_outgroup_bl": round(float(og_chord_bl), 4) if not math.isnan(og_chord_bl) else float("nan"),
        "drosophila_outgroup_bl": round(float(og_dros_bl), 4) if not math.isnan(og_dros_bl) else float("nan"),
    }


def main() -> int:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    mafft_bin = find_tool(["mafft.bat", "mafft"], ["mafft.bat", "mafft"])
    iqtree_bin = find_tool(["iqtree2.exe", "iqtree2"], ["iqtree2.exe", "iqtree2"])
    mafft_ver = get_tool_version(mafft_bin, ["--version"])
    iqtree_ver = get_tool_version(iqtree_bin, ["--version"])
    print(f"[Stage 02] Using MAFFT:   {mafft_bin} ({mafft_ver})", flush=True)
    print(f"[Stage 02] Using IQ-TREE: {iqtree_bin} ({iqtree_ver})", flush=True)

    manifest = load_run_manifest()
    panel_all = pd.read_csv(PROC_DIR / "gene_panel_manifest.csv")
    if "cohort_role" not in panel_all.columns:
        panel_all["cohort_role"] = "primary"
    panel_primary = panel_all[panel_all["cohort_role"] == "primary"].reset_index(drop=True)
    panel_external = panel_all[panel_all["cohort_role"] == "external_validation"].reset_index(drop=True)

    all_res_frames: List[pd.DataFrame] = []
    paralog_rows: List[Dict[str, object]] = []
    model_rows: List[Dict[str, object]] = []

    for _, prow in panel_primary.iterrows():
        gene = str(prow["gene"])
        acc = str(prow["uniprot"])
        print(f"\n[Stage 02] === {gene} [primary] ({acc}) ===", flush=True)

        orth_in = RAW_DIR / f"orthologs_{gene}.fasta"
        par_in = RAW_DIR / f"with_paralogs_{gene}.fasta"
        msa_clean_path = PROC_DIR / f"msa_clean_{gene}.fasta"
        msa_par_path = PROC_DIR / f"msa_paralog_{gene}.fasta"

        mafft_clean_method = run_mafft_linsi(mafft_bin, orth_in, msa_clean_path, mafft_ver, manifest)
        mafft_par_method = run_mafft_linsi(mafft_bin, par_in, msa_par_path, mafft_ver, manifest)

        clean_recs = read_fasta(msa_clean_path)
        par_recs = read_fasta(msa_par_path)

        df_clean = extract_human_anchored_metrics(clean_recs, acc)
        df_par = extract_human_anchored_metrics(par_recs, acc)

        if len(df_clean) != int(prow["protein_aa_len"]):
            raise RuntimeError(f"Human residue count mismatch in clean MSA for {gene}: {len(df_clean)} vs {prow['protein_aa_len']}")

        # IQ-TREE2 ML site-specific evolutionary rates on ortholog-clean MSA
        # Force rate-heterogeneous models (G, I+G, R) so ultraconserved genes like PTEN always emit empirical Bayes site rates
        iq_prefix = PROC_DIR / f"iqtree_rate_{gene}"
        run_iqtree(
            iqtree_bin, msa_clean_path, iq_prefix, model="MFP", tool_version=iqtree_ver,
            manifest=manifest, with_rate=True, with_boot=False, mrate="G,I+G,R",
        )
        site_rates = parse_iqtree_rates(Path(f"{iq_prefix}.rate"))
        mstats = parse_iqtree_model_and_stats(Path(f"{iq_prefix}.iqtree"))
        if int(mstats["iqtree_pi_sites"]) <= 0:
            raise RuntimeError(f"Failed to parse positive iqtree_pi_sites for {gene}!")

        model_rows.append({
            "gene": gene,
            "cohort_role": "primary",
            "n_orthologs": len(clean_recs),
            "msa_cols": len(clean_recs[0][1]),
            "mafft_method_clean": mafft_clean_method,
            "mafft_method_paralog": mafft_par_method,
            "best_model_bic": mstats["best_model_bic"],
            "total_tree_length": mstats["total_tree_length"],
            "log_likelihood": mstats["log_likelihood"],
            "iqtree_pi_sites": mstats["iqtree_pi_sites"],
        })

        df_clean["ml_rate"] = df_clean["msa_col_1based"].map(lambda c: site_rates.get(int(c), float("nan")))
        n_nan_rates = int(df_clean["ml_rate"].isna().sum())
        if n_nan_rates > 0:
            raise RuntimeError(f"CRITICAL: {n_nan_rates} NaN ml_rate values detected for {gene}!")

        df_clean["shannon_entropy_paralog"] = df_par["shannon_entropy"].values
        df_clean["gap_frac_paralog"] = df_par["gap_frac"].values
        df_clean["conservation_paralog"] = df_par["conservation_norm"].values
        df_clean["delta_entropy_paralog"] = (df_clean["shannon_entropy_paralog"] - df_clean["shannon_entropy"]).round(5)
        df_clean["gene"] = gene
        df_clean["uniprot"] = acc
        all_res_frames.append(df_clean)

        # Quantify paralog contamination shift (H1)
        delta = df_clean["delta_entropy_paralog"].values
        rho, p_rho = spearmanr(df_clean["shannon_entropy"], df_clean["shannon_entropy_paralog"])
        n_shift_gt_02 = int((np.abs(delta) >= 0.20).sum())
        n_inflated = int((delta >= 0.20).sum())
        paralog_rows.append({
            "gene": gene,
            "n_residues": len(df_clean),
            "n_orthologs": len(clean_recs),
            "n_human_paralogs_added": int(prow["n_human_paralogs"]),
            "mean_entropy_clean": round(float(df_clean["shannon_entropy"].mean()), 4),
            "mean_entropy_paralog": round(float(df_clean["shannon_entropy_paralog"].mean()), 4),
            "mean_delta_entropy": round(float(np.mean(delta)), 4),
            "median_delta_entropy": round(float(np.median(delta)), 4),
            "pct_residues_abs_delta_ge_020": round(100.0 * n_shift_gt_02 / len(df_clean), 2),
            "n_residues_entropy_inflated_ge_020": n_inflated,
            "spearman_rho_clean_vs_paralog": round(float(rho), 4),
            "spearman_p": float(p_rho),
            "mean_ml_rate": round(float(df_clean["ml_rate"].mean()), 4),
            "pct_strictly_conserved_clean_h_lt_01": round(100.0 * float((df_clean["shannon_entropy"] < 0.10).mean()), 2),
        })
        print(
            f"  [OK] {gene}: H_clean={df_clean['shannon_entropy'].mean():.3f} -> H_paralog={df_clean['shannon_entropy_paralog'].mean():.3f} "
            f"(ΔH={np.mean(delta):+.3f}, rho={rho:.3f}) | ml_rate_mean={df_clean['ml_rate'].mean():.3f} | PI={mstats['iqtree_pi_sites']} | model={mstats['best_model_bic']}",
            flush=True,
        )

    phylo_df = pd.concat(all_res_frames, ignore_index=True)
    phylo_df.to_csv(PROC_DIR / "per_residue_phylo_features.csv", index=False)
    pd.DataFrame(paralog_rows).to_csv(TABLES_DIR / "paralog_conservation_audit.csv", index=False)
    pd.DataFrame(model_rows).to_csv(TABLES_DIR / "iqtree_gene_models.csv", index=False)

    # External validation panel (ortholog-clean MSA + IQ-TREE2 ML rates only — never used in training)
    if len(panel_external) > 0:
        ext_frames: List[pd.DataFrame] = []
        ext_model_rows: List[Dict[str, object]] = []
        for _, prow in panel_external.iterrows():
            gene = str(prow["gene"])
            acc = str(prow["uniprot"])
            print(f"\n[Stage 02] === {gene} [external_validation] ({acc}) ===", flush=True)
            orth_in = RAW_DIR / f"orthologs_{gene}.fasta"
            msa_clean_path = PROC_DIR / f"msa_clean_{gene}.fasta"
            mafft_method = run_mafft_linsi(mafft_bin, orth_in, msa_clean_path, mafft_ver, manifest)
            clean_recs = read_fasta(msa_clean_path)
            df_clean = extract_human_anchored_metrics(clean_recs, acc)
            if len(df_clean) != int(prow["protein_aa_len"]):
                raise RuntimeError(f"Human residue count mismatch in external MSA for {gene}: {len(df_clean)} vs {prow['protein_aa_len']}")
            iq_prefix = PROC_DIR / f"iqtree_rate_{gene}"
            run_iqtree(
                iqtree_bin, msa_clean_path, iq_prefix, model="MFP", tool_version=iqtree_ver,
                manifest=manifest, with_rate=True, with_boot=False, mrate="G,I+G,R",
            )
            site_rates = parse_iqtree_rates(Path(f"{iq_prefix}.rate"))
            mstats = parse_iqtree_model_and_stats(Path(f"{iq_prefix}.iqtree"))
            df_clean["ml_rate"] = df_clean["msa_col_1based"].map(lambda c: site_rates.get(int(c), float("nan")))
            if int(df_clean["ml_rate"].isna().sum()) > 0:
                raise RuntimeError(f"NaN ml_rate values detected for external gene {gene}!")
            df_clean["gene"] = gene
            df_clean["uniprot"] = acc
            ext_frames.append(df_clean)
            ext_model_rows.append({
                "gene": gene,
                "cohort_role": "external_validation",
                "n_orthologs": len(clean_recs),
                "msa_cols": len(clean_recs[0][1]),
                "mafft_method_clean": mafft_method,
                "best_model_bic": mstats["best_model_bic"],
                "total_tree_length": mstats["total_tree_length"],
                "log_likelihood": mstats["log_likelihood"],
                "iqtree_pi_sites": mstats["iqtree_pi_sites"],
            })
            print(f"  [OK] {gene} [EXT]: H_clean={df_clean['shannon_entropy'].mean():.3f} | ml_rate_mean={df_clean['ml_rate'].mean():.3f} | PI={mstats['iqtree_pi_sites']} | model={mstats['best_model_bic']}", flush=True)
        pd.concat(ext_frames, ignore_index=True).to_csv(PROC_DIR / "per_residue_phylo_features_external.csv", index=False)
        pd.DataFrame(ext_model_rows).to_csv(TABLES_DIR / "external_iqtree_models.csv", index=False)

    # ==========================================================================
    # H2: TP53 / TP63 / TP73 Multi-Domain Phylogenetic LBA & Over-Trimming Audit
    # ==========================================================================
    print("\n[Stage 02] === H2: TP53/TP63/TP73 Phylogenetic LBA & Over-Trimming Stress-Test ===", flush=True)
    fam_in = RAW_DIR / "tp53_family_phylo_panel.fasta"
    fam_msa_full = PROC_DIR / "msa_tp53_family_full.fasta"
    run_mafft_linsi(mafft_bin, fam_in, fam_msa_full, mafft_ver, manifest)

    full_recs = read_fasta(fam_msa_full)
    prox_recs = [(h, s) for h, s in full_recs if "Drosophila" not in h]

    # Condition A: Reference (Proximal outgroup + smart-gap trimming + MFP)
    prox_sg, _, st_sg = clipkit_smart_gap_trim(prox_recs)
    fa_prox_sg = PROC_DIR / "msa_tp53_family_prox_smartgap.fasta"
    write_fasta(prox_sg, fa_prox_sg)

    # Condition B1/B2: Distant saturated outgroup (Drosophila Q9N6D8) + smart-gap trimming
    dist_sg, _, st_dist_sg = clipkit_smart_gap_trim(full_recs)
    fa_dist_sg = PROC_DIR / "msa_tp53_family_dist_smartgap.fasta"
    write_fasta(dist_sg, fa_dist_sg)

    # Condition C: Aggressive over-trimming (>=95% occupancy) on proximal panel
    prox_ov, _, st_ov = aggressive_trim(prox_recs, max_gap_frac=0.05)
    fa_prox_ov = PROC_DIR / "msa_tp53_family_prox_overtrimmed.fasta"
    write_fasta(prox_ov, fa_prox_ov)

    designs = [
        ("Tree_A_Reference_Proximal_SmartGap_MFP", fa_prox_sg, "iqtree_tp53_family_ref", "MFP", st_sg),
        ("Tree_B1_DistantOutgroup_LBA_Poisson", fa_dist_sg, "iqtree_tp53_family_dist_poisson", "Poisson", st_dist_sg),
        ("Tree_B2_DistantOutgroup_MFP", fa_dist_sg, "iqtree_tp53_family_dist_mfp", "MFP", st_dist_sg),
        ("Tree_C_OverTrimmed_95Occ_MFP", fa_prox_ov, "iqtree_tp53_family_overtrim", "MFP", st_ov),
    ]

    lba_rows: List[Dict[str, object]] = []
    for label, aln_fa, pref_name, mod, tstats in designs:
        prefix = PROC_DIR / pref_name
        run_iqtree(
            iqtree_bin, aln_fa, prefix, model=mod, tool_version=iqtree_ver,
            manifest=manifest, with_rate=False, with_boot=True,
        )
        mstats = parse_iqtree_model_and_stats(Path(f"{prefix}.iqtree"))
        nwk_stats = parse_newick_metrics(Path(f"{prefix}.treefile"))
        row = {
            "design": label,
            "treefile": f"data/processed/{pref_name}.treefile",
            "model_spec": mod,
            "best_model_bic": mstats["best_model_bic"],
            "raw_msa_cols": tstats["raw_cols"],
            "retained_cols": tstats["retained_cols"],
            "pct_cols_retained": round(100.0 * tstats["retained_cols"] / max(tstats["raw_cols"], 1), 1),
            "raw_pi_sites": tstats["raw_pi_sites"],
            "retained_pi_sites": tstats["retained_pi_sites"],
            "pct_pi_retained": round(100.0 * tstats["retained_pi_sites"] / max(tstats["raw_pi_sites"], 1), 1),
            "total_tree_length": mstats["total_tree_length"],
            "log_likelihood": mstats["log_likelihood"],
        }
        row.update(nwk_stats)
        lba_rows.append(row)
        print(
            f"  [OK] {label}: tips={nwk_stats['n_tips']}, cols={tstats['retained_cols']}/{tstats['raw_cols']}, "
            f"PI={tstats['retained_pi_sites']}, len={mstats['total_tree_length']:.2f}, "
            f"med_ing_bl={nwk_stats['median_ingroup_tip_bl']}, mean_UFBoot={nwk_stats['mean_ufboot']}%, dual_strong={nwk_stats['pct_dual_strong']}%",
            flush=True,
        )

    pd.DataFrame(lba_rows).to_csv(TABLES_DIR / "phylo_trimming_lba_audit.csv", index=False)
    save_run_manifest(manifest)
    print("\n[DONE] Stage 02 complete.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
