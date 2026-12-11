#!/bin/bash
# ---------------------------------------------------------------------------
# Mini-task 2 (task2): all paths and settings in one place.
# Paths are relative to the project root (the folder with scripts/ and pipelines/).
# The scripts in task2/scripts/ contain no paths: they get them from here.
# ---------------------------------------------------------------------------

# --- inputs from Phase 1 -----------------------------------------------------
VCF_PATTERN=data/processed/500samples/chr%s_500samples.vcf.gz   # %s = chromosome number
ANNOTATION=data/annotations/master_annotation_table_extended.tsv
GTF=data/annotations/gencode.v50.annotation.gtf.gz
REFERENCE=data/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa
CHROMOSOMES=$(seq 1 22)

# --- 1000 Genomes accessibility mask (see README) ------------------------------
MASK=pipelines/task2/data/20160622.allChr.mask.bed               # Strict mask

# --- decisions of the analysis --------------------------------------------------
MIN_GENES=3          # report families with at least this many usable genes
MIN_ACCESSIBLE=0.5   # use genes with at least this share of accessible CDS
MIN_DEL_AF=0.01      # deletions at least this common count as "common"

# --- outputs ----------------------------------------------------------------
TASK_DIR=pipelines/task2
SCRIPTS=$TASK_DIR/scripts
OUT=$TASK_DIR/results
FIGURES=$OUT/figures
N_PARALLEL=4         # chromosomes processed at the same time
