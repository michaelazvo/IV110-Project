#!/usr/bin/env bash
# Mask a finished unmasked run on a laptop (no cluster).  Usage:
#   RUN=/path/to/finished/out MASK=/path/to/20160622.allChr.mask.bed OUT=/path/to/new/out_masked bash run_offline.sh
set -euo pipefail
PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; cd "$PIPE_DIR"
: "${RUN:?set RUN}"; : "${MASK:?set MASK}"; : "${OUT:?set OUT}"
N_ALLELES="${N_ALLELES:-1000}"; RARE_MAF="${RARE_MAF:-0.01}"; COMMON_MAF="${COMMON_MAF:-0.05}"
python3 07_mask_offline.py --run "$RUN" --mask "$MASK" --outdir "$OUT" --min-accessible "${MIN_ACCESSIBLE:-0.5}" --min-family-size "${MIN_FAMILY_SIZE:-3}" ${GENE_LIST:+--gene-list "$GENE_LIST"} ${EXCLUDE_GENES:+--exclude-genes "$EXCLUDE_GENES"}
CHROMS=$(ls "$OUT/variants" | sed -E 's/^chr([0-9]+)\..*/\1/' | sort -n | tr '\n' ' ')
mkdir -p "$OUT/results" "$OUT/figures"
python3 03_count_variants.py --genes "$OUT/genes/selected_genes.tsv" --cds "$OUT/genes/cds_intervals.tsv" --variants-dir "$OUT/variants" --outdir "$OUT/results" --chroms $CHROMS --rare "$RARE_MAF" --common "$COMMON_MAF" --n-alleles "$N_ALLELES"
python3 04_family_summary.py --gene-counts "$OUT/results/gene_counts.tsv" --out "$OUT/results/family_summary.tsv" --n-alleles "$N_ALLELES"
python3 05_plots.py --indir "$OUT/results" --figdir "$OUT/figures" --n-alleles "$N_ALLELES"
python3 06_qc_literature.py --outdir "$OUT" --n-alleles "$N_ALLELES" ${COMPARE:+--compare "$COMPARE"}
echo "DONE. Results: $OUT/results  Figures: $OUT/figures"
