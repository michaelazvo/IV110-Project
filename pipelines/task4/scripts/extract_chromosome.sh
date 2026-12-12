#!/bin/bash
# Allele counts (AC, AN) per super-population for the biallelic SNVs of one chromosome, from its genotypes.
# Usage: extract_chromosome.sh VCF BED GROUPS OUTPUT.tsv.gz     (GROUPS: sample <tab> super-population)
set -euo pipefail
vcf=$1 bed=$2 groups=$3 output=$4

header='chrom\tpos\tref\talt'
format='%CHROM\t%POS\t%REF\t%ALT'
for pop in AFR EUR EAS SAS AMR; do
    header+="\t${pop}_AC\t${pop}_AN"
    format+="\t%INFO/AC_${pop}{0}\t%INFO/AN_${pop}"
done

{
    printf "$header\n"
    # The INFO fields of the source VCF are removed first, so every count comes from the genotypes
    bcftools view -R "$bed" --regions-overlap 0 -m2 -M2 -v snps -Ou "$vcf" |
        bcftools annotate -x INFO -Ou |
        bcftools +fill-tags -Ou -- -S "$groups" -t AC,AN |
        bcftools query -f "$format\n"
} | gzip -n > "$output"
