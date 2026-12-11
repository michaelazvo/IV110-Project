
#!/usr/bin/env bash
set -euo pipefail

PROJECT="/storage/brno2/home/dusky_v/iv110-shared"
RAW="$PROJECT/data/raw"

BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV"

mkdir -p "$RAW"

# download_file() {
#     local filename="$1"
#     local url="$BASE/$filename"

#     echo "Downloading or resuming: $filename"

#     wget -c \
#         --tries=5 \
#         --timeout=60 \
#         --waitretry=15 \
#         --directory-prefix="$RAW" \
#         "$url"

#     test -s "$RAW/$filename"
# }

# # Chromosomes 1–22
# for chr in $(seq 1 22); do
#     echo "========== Chromosome $chr =========="

#     filename="1kGP_high_coverage_Illumina.chr${chr}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"

#     download_file "$filename"
#     download_file "${filename}.tbi"

#     echo "Chromosome $chr downloaded"
# done

# # Chromosome X uses a separate v2 filename
# echo "========== Chromosome X =========="

# filename="1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"

# download_file "$filename"
# download_file "${filename}.tbi"

# echo "All requested downloads completed."

download_chromosome() {
    local chr="$1"
    local filename

    if [[ "$chr" == "X" ]]; then
        filename="1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"
    else
        filename="1kGP_high_coverage_Illumina.chr${chr}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    fi

    echo "======================================"
    echo "Chromosome $chr"
    echo "Started: $(date)"
    echo "======================================"

    # Resumes existing partial files when possible
    wget -c --tries=10 --timeout=120 --waitretry=20 \
         --progress=dot:giga \
         -P "$RAW" \
         "$BASE/$filename"

    wget -c --tries=10 --timeout=120 --waitretry=20 \
         -P "$RAW" \
         "$BASE/$filename.tbi"

    # Verify compressed VCF and presence of index
    echo "Validating chromosome $chr..."

    gzip -t "$RAW/$filename"
    test -s "$RAW/$filename.tbi"

    echo "Chromosome $chr: OK"
    echo "Finished: $(date)"
}

for chr in $(seq 1 22) X; do
    download_chromosome "$chr"
done

echo "======================================"
echo "ALL 23 CHROMOSOMES DOWNLOADED"
echo "Completed: $(date)"
echo "======================================"
