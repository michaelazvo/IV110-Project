#!/bin/bash
# Mini-task 4 (task4): all paths and settings in one place.
# Paths are relative to the project root. The Python scripts contain no paths: they get them from here.

PYTHON=${PYTHON:-python3}     # 3.10 or newer with numpy, pandas and scipy

# --- inputs from Phase 1 -----------------------------------------------------
ANNOTATION=data/annotations/master_annotation_table_extended.tsv
VCF_DIR=data/processed/500samples
SAMPLES=metadata/selected_metadata_500samples.tsv

# --- inputs from mini-tasks 1 and 2 ------------------------------------------
TASK1=pipelines/zuzana_minitask/out/mini1              # output folder of mini-task 1 (genes/, results/, variants/)
TASK2=pipelines/task2/results
MASK=pipelines/task2/data/20160622.allChr.mask.bed     # Strict mask, same file as task2

# --- decisions of the analysis -----------------------------------------------
MIN_GENES=3              # rank families with at least this many usable genes
MIN_ACCESSIBLE=0.5       # use genes with at least this share of accessible CDS
CUTOFFS="10 15 20 25"    # families taken from each end of a ranking; 15 is the main analysis
PERMUTATIONS=1000000     # random family sets; q-values are unstable well below this
SEED=42
WINDOWS_MB="5 10"        # widths of the genomic windows
MIN_WINDOW_BP=10000      # rank windows with at least this much accessible CDS

# --- outputs -----------------------------------------------------------------
TASK_DIR=pipelines/task4
SCRIPTS=$TASK_DIR/scripts
OUT=$TASK_DIR/results
COUNTS=$OUT/population_counts      # written by pbs/extract_population.pbs
