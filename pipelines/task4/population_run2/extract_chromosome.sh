#!/usr/bin/env bash
set -euo pipefail

vcf=${1:?Expected an indexed VCF}
bed=${2:?Expected a chromosome-specific BED}
groups=${3:?Expected a bcftools sample-group file}
output=${4:?Expected an output TSV.gz path}

header='chrom\tpos\tref\talt'
format='%CHROM\t%POS\t%REF\t%ALT'
for pop in AFR EUR EAS SAS AMR; do
    header+="\\t${pop}_AC\\t${pop}_AN"
    format+="\\t%INFO/AC_${pop}{0}\\t%INFO/AN_${pop}"
done
header+='\tpooled_AC\tpooled_AN'
format+='\t%INFO/AC{0}\t%INFO/AN\n'

{
    printf '%b\n' "$header"
    if [[ -s $bed ]]; then
        # Clear source INFO fields before adding counts from the GT calls.
        bcftools view -R "$bed" --regions-overlap 0 -m2 -M2 -v snps -Ou "$vcf" |
            bcftools annotate -x INFO -Ou |
            bcftools +fill-tags -Ou -- -S "$groups" -t AC,AN |
            bcftools query -f "$format"
    fi
} | gzip -n -c > "$output"
