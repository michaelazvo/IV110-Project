#!/usr/bin/env bash
# =============================================================================
# Configuration for phase 1b (reference genome + extended annotation table).
# Builds on config.sh; kept separate so phase 1 jobs are never affected.
# =============================================================================
source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

export ANNOT="$PROJECT/data/annotations"
export REF_DIR="$PROJECT/data/reference"

# Same reference the 1kGP high-coverage data were aligned to
export REF_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
export REF_FASTA="$REF_DIR/GRCh38_full_analysis_set_plus_decoy_hla.fa"

# UCSC cytogenetic bands for hg38 (= GRCh38 coordinates, 'chr' prefix)
export CYTOBAND_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz"
export CYTOBAND="$REF_DIR/cytoBand.hg38.txt.gz"

export GENCODE_GTF="$ANNOT/gencode.v50.annotation.gtf.gz"
export HGNC_FILE="$ANNOT/hgnc_complete_set.txt"
export ANNOT_AUTOSOMES="$ANNOT/master_annotation_table_autosomes.tsv"

# Outputs
export ANNOT_EXTENDED="$ANNOT/master_annotation_table_extended.tsv"
export GENES_BED="$ANNOT/genes_autosomes.bed"
export GENES_BED_PC="$ANNOT/genes_autosomes_protein_coding.bed"
export FAMILY_TABLE="$ANNOT/gene_families_summary.tsv"
export ANNOT_REPORT="$PROJECT/qc/annotation_extended_summary.txt"
