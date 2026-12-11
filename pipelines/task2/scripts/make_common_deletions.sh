#!/bin/bash
# Usage: bash make_common_deletions.sh VCF_PATTERN OUTPUT_BED [MIN_AF]
#   VCF_PATTERN: path of one chromosome VCF with %s for the chromosome number
# Common deletions (SVTYPE=DEL, allele frequency >= MIN_AF, default 0.01) of the
# 500 Phase 1 individuals, chr1-22, as BED: chrom, start (0-based), end, AF.
# Deletions are symbolic (<DEL>); start = POS, end = INFO/END.
set -euo pipefail
VCF_PATTERN=$1; OUT=$2; MIN_AF=${3:-0.01}
: > "$OUT"
for c in $(seq 1 22); do
    bcftools query -i "INFO/SVTYPE=\"DEL\" && INFO/AF>=$MIN_AF" \
        -f '%CHROM\t%POS\t%INFO/END\t%INFO/AF\n' "$(printf "$VCF_PATTERN" "$c")" |
    cat >> "$OUT"
done
echo "common deletions: $(wc -l < "$OUT")"
