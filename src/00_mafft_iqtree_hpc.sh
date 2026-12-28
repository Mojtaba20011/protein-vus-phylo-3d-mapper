#!/usr/bin/env bash
# ==============================================================================
# Reference Linux/HPC Pipeline: MAFFT L-INS-i -> ClipKIT -> IQ-TREE2
# Stage 00 (reference companion to Stage 02 Python automation on Windows/Linux)
#
# Usage:
#   bash src/00_mafft_iqtree_hpc.sh data/raw data/processed 4
# ==============================================================================
set -euo pipefail

RAW_DIR="${1:-data/raw}"
OUT_DIR="${2:-data/processed}"
THREADS="${3:-4}"
SEED=42

mkdir -p "${OUT_DIR}"

for GENE in TP53 PTEN BRCA1 GRIN2B MSH2; do
    echo "[${GENE}] Running MAFFT L-INS-i (ortholog-clean)..."
    mafft --localpair --maxiterate 1000 --thread "${THREADS}" \
        "${RAW_DIR}/orthologs_${GENE}.fasta" \
        > "${OUT_DIR}/msa_clean_${GENE}.fasta"

    echo "[${GENE}] Running MAFFT L-INS-i (paralog-contaminated)..."
    mafft --localpair --maxiterate 1000 --thread "${THREADS}" \
        "${RAW_DIR}/with_paralogs_${GENE}.fasta" \
        > "${OUT_DIR}/msa_paralog_${GENE}.fasta"

    echo "[${GENE}] Running IQ-TREE2 ModelFinder + empirical Bayes site rates..."
    iqtree2 \
        -s "${OUT_DIR}/msa_clean_${GENE}.fasta" \
        -m MFP \
        --rate \
        -T "${THREADS}" \
        -seed "${SEED}" \
        -redo \
        -pre "${OUT_DIR}/iqtree_rate_${GENE}"
done

echo "[TP53/TP63/TP73] Running multi-domain phylogenetic LBA stress-test..."
mafft --localpair --maxiterate 1000 --thread "${THREADS}" \
    "${RAW_DIR}/tp53_family_phylo_panel.fasta" \
    > "${OUT_DIR}/msa_tp53_family.fasta"

# Optional ClipKIT trimming on Linux/HPC environments where clipkit is installed
if command -v clipkit >/dev/null 2>&1; then
    clipkit "${OUT_DIR}/msa_tp53_family.fasta" -m smart-gap \
        -o "${OUT_DIR}/msa_tp53_family.smartgap.fasta"
    iqtree2 \
        -s "${OUT_DIR}/msa_tp53_family.smartgap.fasta" \
        -m MFP \
        -B 1000 \
        -alrt 1000 \
        -bnni \
        -T "${THREADS}" \
        -seed "${SEED}" \
        -redo \
        -pre "${OUT_DIR}/iqtree_tp53_family_ref"
fi

echo "Done. Outputs written to ${OUT_DIR}."
