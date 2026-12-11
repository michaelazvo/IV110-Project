#!/usr/bin/env bash
# =============================================================================
# Step 1: select N_PER_SUPERPOP unrelated individuals per super-population.
# Light step (a small download + a stdlib Python script) -> OK on the frontend.
# =============================================================================
set -euo pipefail
source "$(dirname "$(readlink -f "$0")")/config.sh"

mkdir -p "$KGP_DIR"

# 1. 1kGP phase 3 panel (2,504 unrelated individuals, with pop / super_pop / sex)
if [[ ! -s "$KGP_PANEL" ]]; then
    echo "Downloading 1kGP sample panel..."
    wget -q --tries=5 --waitretry=10 -O "$KGP_PANEL.tmp" "$KGP_PANEL_URL"
    mv "$KGP_PANEL.tmp" "$KGP_PANEL"
    sha256sum "$KGP_PANEL" > "$KGP_PANEL.sha256"
fi
test "$(wc -l < "$KGP_PANEL")" -ge 2505 || {
    echo "ERROR: $KGP_PANEL looks truncated (expected 2504 samples + header)"
    exit 1
}

# 2. Selection (sample IDs are cross-checked against the raw chr22 VCF header)
export REF_VCF
REF_VCF="$(raw_vcf 22)"
test -s "$REF_VCF" || { echo "ERROR: missing $REF_VCF"; exit 1; }

python3 "$PROJECT/scripts/select_samples.py"
