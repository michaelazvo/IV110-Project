#!/usr/bin/env bash
# STEP 2 - per chromosome: biallelic SNVs inside CDS of selected genes -> small TSV (CHROM POS REF ALT AC AN MAF)
set -euo pipefail
PIPE_DIR="${PIPE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "$PIPE_DIR/../config.sh"
mkdir -p "$OUT/variants"

extract_one() {
  local c="$1" vcf out
  vcf="$VCF_DIR/chr${c}_500samples.vcf.gz"
  out="$OUT/variants/chr${c}.snv.tsv.gz"
  if [[ -s "$out" && "${FORCE:-0}" != 1 ]]; then echo "chr$c: exists, skipping"; return 0; fi
  [[ -f "$vcf.tbi" || -f "$vcf.csi" ]] || { echo "chr$c: VCF index missing" >&2; return 1; }
  # -v snps : SNVs only | -m2 -M2 : exactly 2 alleles (biallelic) | -R : only CDS regions (BED, 0-based)
  bcftools view -v snps -m2 -M2 -R "$OUT/genes/cds_regions.bed" -Ou "$vcf" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\t%INFO/MAF\n' \
    | gzip -c > "$out.tmp"
  mv "$out.tmp" "$out"
  echo "chr$c: $(zcat "$out" | wc -l) SNVs"
}
export -f extract_one
export VCF_DIR OUT FORCE
printf '%s\n' $CHROMS | xargs -P "$THREADS" -I{} bash -c 'set -euo pipefail; extract_one {}'
