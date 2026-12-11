#!/usr/bin/env bash
# =============================================================================
# Step 2: subset each raw 1kGP chromosome VCF to the selected individuals.
# Run on a compute node (extract_samples.pbs), never on the frontend.
#
# Output: $OUT/chr{N}_${SAMPLE_TAG}.vcf.gz + .tbi
# - safe to re-run: finished chromosomes are skipped
# - writes to *.tmp first, renames only after success
# - chromosomes run in parallel ($PARALLEL), largest first
# =============================================================================
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config.sh"

mkdir -p "$OUT"

# --- Sample list checks ------------------------------------------------------
test -s "$SAMPLES" || { echo "ERROR: missing $SAMPLES (run select_samples.sh)"; exit 1; }
n=$(wc -l < "$SAMPLES")
n_unique=$(sort -u "$SAMPLES" | wc -l)
if [[ "$n" -ne "$N_SAMPLES" || "$n_unique" -ne "$N_SAMPLES" ]]; then
    echo "ERROR: $SAMPLES has $n lines ($n_unique unique), expected $N_SAMPLES"
    exit 1
fi

# --- Allele frequencies for the subset ----------------------------------------
# The INFO AC/AF in the raw file describe all 3,202 people; after subsetting
# they would be wrong. fill-tags recomputes them for the selected samples:
#   AC, AN, AF, MAF                 - all selected individuals
#   AC_AFR, AF_AFR, MAF_AFR, ...    - per super-population (from $POP_GROUPS)
if bcftools plugin -l 2>/dev/null | grep -qw fill-tags; then
    export HAVE_FILLTAGS=1
else
    export HAVE_FILLTAGS=0
    echo "WARNING: bcftools fill-tags plugin not found - INFO AC/AN/AF will"
    echo "         still describe the full 3,202-sample panel and no"
    echo "         per-population frequencies will be added."
fi

# sample<TAB>super_pop from the selection metadata
test -s "$SAMPLE_META" || { echo "ERROR: missing $SAMPLE_META"; exit 1; }
tail -n +2 "$SAMPLE_META" | cut -f1,3 > "$POP_GROUPS"
test "$(wc -l < "$POP_GROUPS")" -eq "$N_SAMPLES" || {
    echo "ERROR: $POP_GROUPS does not have $N_SAMPLES rows"; exit 1; }
diff -q <(sort "$SAMPLES") <(cut -f1 "$POP_GROUPS" | sort) >/dev/null || {
    echo "ERROR: $SAMPLES and $SAMPLE_META list different samples"; exit 1; }

echo "Samples: $N_SAMPLES | filter monomorphic: $FILTER_MONOMORPHIC | parallel: $PARALLEL"

process_chr() {
    set -euo pipefail
    local chr="$1"
    local input output tmp start
    input="$(raw_vcf "$chr")"
    output="$OUT/chr${chr}_${SAMPLE_TAG}.vcf.gz"
    tmp="$OUT/chr${chr}_${SAMPLE_TAG}.tmp.vcf.gz"
    start=$(date +%s)

    test -s "$input" || { echo "ERROR chr$chr: missing $input"; return 1; }

    # Skip only files that are complete AND already free of stale INFO tags
    if [[ -s "$output" && -s "$output.tbi" ]] &&
       [[ "$(bcftools query -l "$output" | wc -l)" -eq "$N_SAMPLES" ]] &&
       ! bcftools view -h "$output" | grep -oE '^##INFO=<ID=[^,]+' | cut -d= -f3 \
           | grep -qE "$STALE_INFO_REGEX"; then
        echo "chr$chr: already done, skipping"
        return 0
    fi

    # INFO tags of this raw file that describe the full panel -> to remove
    local stale
    stale=$(bcftools view -h "$input" | grep -oE '^##INFO=<ID=[^,]+' | cut -d= -f3 \
              | grep -E "$STALE_INFO_REGEX" | sed 's|^|INFO/|' | paste -sd, - || true)

    rm -f "$tmp" "$tmp.tbi"
    echo "chr$chr: started $(date '+%H:%M:%S')"

    local filters=()
    if [[ "$FILTER_MONOMORPHIC" == 1 ]]; then
        # --trim-alt-alleles: drop ALT alleles nobody in the subset carries
        # --min-ac 1        : drop sites with no ALT allele in the subset
        filters=(--trim-alt-alleles --min-ac 1)
    fi

    # 'cat' stands in for the annotate step when there is nothing to remove
    local strip=(cat)
    [[ -n "$stale" ]] && strip=(bcftools annotate -x "$stale" -Ou)

    if [[ "$HAVE_FILLTAGS" == 1 ]]; then
        bcftools view -S "$SAMPLES" "${filters[@]}" -Ou "$input" \
            | "${strip[@]}" \
            | bcftools +fill-tags -Ou -- -t AC,AN,AF,MAF \
            | bcftools +fill-tags -Oz -o "$tmp" -- -S "$POP_GROUPS" -t AC,AN,AF,MAF
    else
        bcftools view -S "$SAMPLES" "${filters[@]}" -Ou "$input" \
            | "${strip[@]}" \
            | bcftools view -Oz -o "$tmp"
    fi

    bcftools index -t "$tmp"

    local count
    count=$(bcftools query -l "$tmp" | wc -l)
    if [[ "$count" -ne "$N_SAMPLES" ]]; then
        echo "ERROR chr$chr: expected $N_SAMPLES samples, found $count"
        return 1
    fi

    mv "$tmp" "$output"
    mv "$tmp.tbi" "$output.tbi"
    echo "chr$chr: OK ($count samples, $(( ($(date +%s) - start) / 60 )) min)"
}
export -f process_chr

# Largest chromosomes first -> better use of parallel slots
order=$(for c in $CHROMS; do
            echo "$(stat -c %s "$(raw_vcf "$c")" 2>/dev/null || echo 0) $c"
        done | sort -rn | awk '{print $2}')

# xargs exits non-zero if any chromosome failed -> set -e stops the script
printf '%s\n' $order | xargs -P "$PARALLEL" -I{} bash -c 'process_chr "$1"' _ {}

echo "ALL CHROMOSOMES PROCESSED ($N_SAMPLES samples)"
