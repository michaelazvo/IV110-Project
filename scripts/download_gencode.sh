#!/usr/bin/env bash
set -euo pipefail

mkdir -p /storage/brno2/home/dusky_v/iv110-shared/data/annotations

wget -c --tries=5 \
  -P /storage/brno2/home/dusky_v/iv110-shared/data/annotations \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz

gzip -t /storage/brno2/home/dusky_v/iv110-shared/data/annotations/gencode.v50.annotation.gtf.gz

sha256sum \
  /storage/brno2/home/dusky_v/iv110-shared/data/annotations/gencode.v50.annotation.gtf.gz \
  > /storage/brno2/home/dusky_v/iv110-shared/data/annotations/gencode.v50.annotation.gtf.gz.sha256

echo "GENCODE v50 downloaded and validated."