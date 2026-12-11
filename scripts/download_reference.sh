#!/usr/bin/env bash
# =============================================================================
# Download the GRCh38 reference (as used by 1kGP high coverage) and UCSC
# cytobands. Safe to re-run: existing complete files are kept.
# =============================================================================
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config_annotation.sh"

mkdir -p "$REF_DIR"

download() {
    local url="$1" dest="$2"
    if [[ -s "$dest" ]]; then
        echo "Already present: $dest"
        return 0
    fi
    echo "Downloading $url"
    wget -c --tries=10 --timeout=120 --waitretry=20 --progress=dot:giga \
         -O "$dest.part" "$url"
    mv "$dest.part" "$dest"
    sha256sum "$dest" > "$dest.sha256"
}

download "$REF_URL" "$REF_FASTA"
download "$CYTOBAND_URL" "$CYTOBAND"

# Sanity checks: FASTA header + known GRCh38 chromosome count
head -c 1 "$REF_FASTA" | grep -q '>' || { echo "ERROR: $REF_FASTA is not FASTA"; exit 1; }
n_auto=$(grep -c -E '^>chr([1-9]|1[0-9]|2[0-2])( |$)' "$REF_FASTA" || true)
if [[ "$n_auto" -ne 22 ]]; then
    echo "ERROR: expected 22 autosomes (chr1..chr22) in $REF_FASTA, found $n_auto"
    exit 1
fi
zcat "$CYTOBAND" | awk '$5=="acen"' | grep -q . || { echo "ERROR: no centromere bands in $CYTOBAND"; exit 1; }

echo "Reference and cytobands OK."
