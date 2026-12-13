#!/usr/bin/env bash
# Mini-task 1 - all paths and settings (the only place with paths). Sourced by pbs/run_task1.pbs and scripts/02_extract_variants.sh.
# Project root = the folder with data/, metadata/ and pipelines/ (PROJECT, or two levels above this file).
P="${PROJECT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
T="$P/pipelines/task1"; TASK2="$P/pipelines/task2"
SCRIPTS="$T/scripts"
OUT="${OUT:-$T/results}"; FIGURES="$OUT/figures"             # outputs (not in git)

# --- Phase 1 data (read-only) ---
ANNOTATION="$P/data/annotations/master_annotation_table_extended.tsv"
GTF="$P/data/annotations/gencode.v50.annotation.gtf.gz"
VCF_DIR="$P/data/processed/500samples"                        # chr{N}_500samples.vcf.gz (+ .tbi)
CHROMS="${CHROMS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22}"
THREADS="${THREADS:-4}"

# --- same accessibility mask as mini-task 2 (BED of ACCESSIBLE positions); MASK=none switches it off ---
MASK="${MASK:-$TASK2/data/20160622.allChr.mask.bed}"
MIN_ACCESSIBLE="${MIN_ACCESSIBLE:-0.5}"                       # keep genes with >= 50 % of the CDS accessible (as in mini-task 2)

# --- team filters ---
MIN_FAMILY_SIZE=3
MAX_N_FRACTION=0.05
RARE_MAF=0.01                                                 # rare: MAF < 1 %
COMMON_MAF=0.05                                               # common: MAF >= 5 %
N_ALLELES=1000                                                # AN = 2 x 500 people

# --- same genes as mini-task 2 (built from its results by scripts/gene_list_from_task2.py) ---
USE_TASK2_GENES="${USE_TASK2_GENES:-1}"                       # 1 = use the genes of mini-task 2 if its results exist
GENE_LIST="${GENE_LIST:-}"                                    # or give your own list (gene_id per line)
EXCLUDE_GENES="${EXCLUDE_GENES:-}"

export P T TASK2 SCRIPTS OUT FIGURES ANNOTATION GTF VCF_DIR CHROMS THREADS MASK MIN_ACCESSIBLE MIN_FAMILY_SIZE MAX_N_FRACTION RARE_MAF COMMON_MAF N_ALLELES USE_TASK2_GENES GENE_LIST EXCLUDE_GENES
