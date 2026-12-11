#!/usr/bin/env bash
# =============================================================================
# Check every extracted chromosome: file + index exist, exact sample set.
# Report: $QC_DIR/sample_validation.tsv
# =============================================================================
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config.sh"

mkdir -p "$QC_DIR"
REPORT="$QC_DIR/sample_validation.tsv"
printf "chromosome\tsamples\tsample_ids_match\tindex_ok\n" > "$REPORT"

test "$(wc -l < "$SAMPLES")" -eq "$N_SAMPLES"
test "$(sort -u "$SAMPLES" | wc -l)" -eq "$N_SAMPLES"

# Per-population frequency tags are expected only if fill-tags is available
CHECK_POP_AF=0
if bcftools plugin -l 2>/dev/null | grep -qw fill-tags; then CHECK_POP_AF=1; fi

failed=0
for chr in $CHROMS; do
    VCF="$OUT/chr${chr}_${SAMPLE_TAG}.vcf.gz"

    if [[ ! -s "$VCF" || ! -s "$VCF.tbi" ]]; then
        echo "ERROR: missing $VCF or its index"
        printf "chr%s\t0\tNO\tNO\n" "$chr" >> "$REPORT"
        failed=1
        continue
    fi

    COUNT=$(bcftools query -l "$VCF" | wc -l)
    if diff -q <(sort "$SAMPLES") <(bcftools query -l "$VCF" | sort) >/dev/null; then
        MATCH="YES"
    else
        MATCH="NO"
    fi
    if bcftools index -n "$VCF" >/dev/null 2>&1; then INDEX="YES"; else INDEX="NO"; fi

    printf "chr%s\t%s\t%s\t%s\n" "$chr" "$COUNT" "$MATCH" "$INDEX" >> "$REPORT"
    echo "chr$chr: $COUNT samples, match=$MATCH, index=$INDEX"

    if [[ "$COUNT" -ne "$N_SAMPLES" || "$MATCH" != YES || "$INDEX" != YES ]]; then
        failed=1
    fi

    header=$(bcftools view -h "$VCF")
    stale=$(grep -oE '^##INFO=<ID=[^,]+' <<< "$header" | cut -d= -f3 \
              | grep -E "$STALE_INFO_REGEX" | paste -sd' ' - || true)
    if [[ -n "$stale" ]]; then
        echo "ERROR: chr$chr still has full-panel INFO tags: $stale"
        failed=1
    fi

    if [[ "$CHECK_POP_AF" == 1 ]]; then
        for tag in AF MAF $(for sp in $SUPERPOPS; do echo "AF_$sp MAF_$sp"; done); do
            if ! grep -q "^##INFO=<ID=${tag}," <<< "$header"; then
                echo "ERROR: chr$chr is missing INFO/$tag"
                failed=1
            fi
        done
    fi
done

if [[ "$failed" -ne 0 ]]; then
    echo "VALIDATION FAILED - see $REPORT"
    exit 1
fi

# Document the INFO fields the team works with (from the first chromosome)
FIELDS="$QC_DIR/vcf_info_fields.tsv"
first=${CHROMS%% *}
{
    printf "id\tnumber\ttype\tdescription\n"
    # attributes are read by name, so their order in the header does not matter
    bcftools view -h "$OUT/chr${first}_${SAMPLE_TAG}.vcf.gz" | grep '^##INFO=' \
        | while IFS= read -r line; do
              printf '%s\t%s\t%s\t%s\n' \
                  "$(sed -E 's/.*[<,]ID=([^,>]+).*/\1/' <<< "$line")" \
                  "$(sed -E 's/.*[<,]Number=([^,>]+).*/\1/' <<< "$line")" \
                  "$(sed -E 's/.*[<,]Type=([^,>]+).*/\1/' <<< "$line")" \
                  "$(sed -E 's/.*Description="([^"]*)".*/\1/' <<< "$line")"
          done
} > "$FIELDS"
echo "INFO fields: $FIELDS"
echo "All chromosomes passed sample and index checks. Report: $REPORT"
