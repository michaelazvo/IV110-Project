#!/usr/bin/env bash
# =============================================================================
# Step 3: bcftools stats (with per-sample stats) for every chromosome.
# Output: $QC_DIR/chr{N}_${SAMPLE_TAG}.stats.txt
# =============================================================================
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config.sh"

mkdir -p "$QC_DIR"

qc_chr() {
    set -euo pipefail
    local chr="$1"
    local vcf="$OUT/chr${chr}_${SAMPLE_TAG}.vcf.gz"
    local stats="$QC_DIR/chr${chr}_${SAMPLE_TAG}.stats.txt"

    test -s "$vcf" || { echo "ERROR chr$chr: missing $vcf"; return 1; }
    if [[ -s "$stats" && "$stats" -nt "$vcf" ]]; then
        echo "chr$chr: stats up to date, skipping"
        return 0
    fi

    bcftools stats -s - "$vcf" > "$stats.tmp"
    mv "$stats.tmp" "$stats"
    echo "chr$chr: QC OK"
}
export -f qc_chr

printf '%s\n' $CHROMS | xargs -P "$PARALLEL" -I{} bash -c 'qc_chr "$1"' _ {}

echo "QC completed for all chromosomes."
