#!/usr/bin/env bash
set -euo pipefail

mkdir -p /storage/brno2/home/dusky_v/iv110-shared/data/annotations

wget -c --tries=5 --waitretry=10 \
  -P /storage/brno2/home/dusky_v/iv110-shared/data/annotations/ \
  https://data.pantherdb.org/ftp/sequence_classifications/19.0/PANTHER_Sequence_Classification_files/PTHR19.0_human

test -s /storage/brno2/home/dusky_v/iv110-shared/data/annotations/PTHR19.0_human

sha256sum /storage/brno2/home/dusky_v/iv110-shared/data/annotations/PTHR19.0_human \
  > /storage/brno2/home/dusky_v/iv110-shared/data/annotations/PTHR19.0_human.sha256

echo "PANTHER 19.0 downloaded successfully."