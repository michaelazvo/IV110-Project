#!/usr/bin/env bash
set -euo pipefail

wget -c --tries=5 \
  -O /storage/brno2/home/dusky_v/iv110-shared/data/annotations/hgnc_complete_set.txt \
  https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt

test -s /storage/brno2/home/dusky_v/iv110-shared/data/annotations/hgnc_complete_set.txt

sha256sum \
  /storage/brno2/home/dusky_v/iv110-shared/data/annotations/hgnc_complete_set.txt \
  > /storage/brno2/home/dusky_v/iv110-shared/data/annotations/hgnc_complete_set.txt.sha256

echo "HGNC downloaded successfully."