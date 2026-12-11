#!/usr/bin/env bash
# =============================================================================
# Central configuration for phase 1 of the IV110 pipeline.
#
# Every phase-1 script sources this file, so sample count, paths and options
# are changed in ONE place. To run a Python step by hand:
#     source /storage/brno2/home/dusky_v/iv110-shared/scripts/config.sh
#     python3 "$PROJECT/scripts/summarize_qc.py"
# Any variable can be overridden from the environment, e.g.
#     N_PER_SUPERPOP=20 bash scripts/run_phase1.sh
# =============================================================================

export PROJECT="${PROJECT:-/storage/brno2/home/dusky_v/iv110-shared}"

# --- Sample selection --------------------------------------------------------
export N_PER_SUPERPOP="${N_PER_SUPERPOP:-100}"   # individuals per super-population
export SUPERPOPS="AFR AMR EAS EUR SAS"
export N_SAMPLES=$(( N_PER_SUPERPOP * 5 ))       # 100 x 5 = 500
export SAMPLE_TAG="${N_SAMPLES}samples"          # used in all file/dir names
export SEED="${SEED:-42}"                        # fixed seed -> reproducible selection
# 1 = keep the original 100 individuals inside the new 500 (if they are
#     unrelated), so earlier results stay comparable. 0 = select from scratch.
export KEEP_PREVIOUS="${KEEP_PREVIOUS:-1}"

# --- Extraction options ------------------------------------------------------
# 1 = drop sites where none of the selected individuals carries an ALT allele
#     (and trim ALT alleles absent from the subset). Recommended: such sites
#     carry no information about these people and only inflate counts.
export FILTER_MONOMORPHIC="${FILTER_MONOMORPHIC:-1}"
# Chromosomes processed in parallel. Keep ncpus in the .pbs files >= 2x this.
export PARALLEL="${PARALLEL:-4}"

# Autosomes only: chrX is excluded by team decision (hemizygous in males,
# would need sex-aware handling). To include it again, append " X".
export CHROMS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22"

# --- Paths -------------------------------------------------------------------
export RAW="$PROJECT/data/raw"
export META_DIR="$PROJECT/metadata"
export KGP_DIR="$META_DIR/1kgp"
# Phase 3 panel = the 2,504 UNRELATED 1kGP individuals, with pop/super_pop/sex.
export KGP_PANEL_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
export KGP_PANEL="$KGP_DIR/integrated_call_samples_v3.20130502.ALL.panel"

export PREVIOUS_SAMPLES="$META_DIR/selected_samples.txt"          # original 100
export SAMPLES="$META_DIR/selected_samples_${SAMPLE_TAG}.txt"
export SAMPLE_META="$META_DIR/selected_metadata_${SAMPLE_TAG}.tsv"
export SELECTION_SUMMARY="$META_DIR/selection_summary_${SAMPLE_TAG}.txt"
# sample<TAB>super_pop, used by bcftools +fill-tags -S for per-population
# allele frequencies (INFO AF_AFR, AF_AMR, ... in the extracted VCFs)
export POP_GROUPS="$META_DIR/superpop_groups_${SAMPLE_TAG}.tsv"
# INFO tags inherited from the raw 1kGP file that describe the full 3,202-sample
# panel (not our subset) and are not recomputed -> removed during extraction.
# (AC/AN/AF/MAF and their per-population versions ARE recomputed and kept.)
export STALE_INFO_REGEX='_unrel$|^AC_Hom|^AC_Het|^HWE|^ExcHet'

export OUT="$PROJECT/data/processed/$SAMPLE_TAG"
export QC_DIR="$PROJECT/qc/$SAMPLE_TAG"
export FIG_DIR="$PROJECT/results/figures/$SAMPLE_TAG"
export LOG_DIR="$PROJECT/logs"

# Optional: force a specific Python interpreter (must have numpy + matplotlib).
export PYTHON="${PYTHON:-}"

# --- Helpers -----------------------------------------------------------------
# Path of the raw 1kGP VCF for one chromosome (chrX has a separate v2 file).
raw_vcf() {
    local chr="$1"
    if [[ "$chr" == "X" ]]; then
        echo "$RAW/1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"
    else
        echo "$RAW/1kGP_high_coverage_Illumina.chr${chr}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    fi
}
export -f raw_vcf

# First Python that can import numpy + matplotlib.
pick_python() {
    local p
    for p in "$PYTHON" "$PROJECT/.venv/bin/python" "$PROJECT/.conda-env/bin/python" python3; do
        [[ -n "$p" ]] || continue
        if "$p" -c "import numpy, matplotlib" >/dev/null 2>&1; then
            echo "$p"
            return 0
        fi
    done
    return 1
}
export -f pick_python
