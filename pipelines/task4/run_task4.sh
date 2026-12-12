#!/bin/bash
# Mini-task 4: family rankings, chromosome arms, genomic windows and super-populations.
# Run from the project root:   bash pipelines/task4/run_task4.sh
# Paths and settings: pipelines/task4/config.sh
set -euo pipefail
source pipelines/task4/config.sh
for f in $ANNOTATION $MASK $TASK1/results/gene_counts.tsv $TASK2/genes_cds_all.tsv; do
    test -s $f || { echo "input not found: $f (see pipelines/task4/README.md)"; exit 1; }
done
mkdir -p $OUT

echo "1. family rankings  $(date +%H:%M)"
"$PYTHON" $SCRIPTS/rank_families.py --outdir $OUT --min-genes $MIN_GENES --min-accessible $MIN_ACCESSIBLE \
    --task1-families $TASK1/results/family_summary.tsv --task1-genes $TASK1/results/gene_counts.tsv \
    --task2-families $TASK2/families_cds.tsv --task2-genes $TASK2/genes_cds_all.tsv \
    --task2-excluded $TASK2/families_cds_excluded_genes.tsv \
    --cds-intervals $TASK1/genes/cds_intervals.tsv --variants-dir $TASK1/variants --mask $MASK

echo "2. chromosome arms  $(date +%H:%M)"
"$PYTHON" $SCRIPTS/arm_enrichment.py --families $OUT/families.tsv --genes $OUT/genes.tsv --annotation $ANNOTATION \
    --cutoffs $CUTOFFS --permutations $PERMUTATIONS --seed $SEED --out $OUT/arm_enrichment.tsv

echo "3. genomic windows  $(date +%H:%M)"
"$PYTHON" $SCRIPTS/window_density.py --accessible-cds $OUT/accessible_cds.tsv.gz --variants-dir $TASK1/variants \
    --task2-logs $TASK2/genes_by_chr --window-mb $WINDOWS_MB --min-bp $MIN_WINDOW_BP \
    --out $OUT/windows.tsv --bed $OUT/accessible_cds.bed

if [ ! -d $COUNTS ]; then
    echo "Step 4 reads the VCFs on MetaCentrum. Submit it, then run this script again when it has finished:"
    echo "    qsub -v PROJECT=\$PWD pipelines/task4/pbs/extract_population.pbs"
    exit 0
fi

echo "5. super-populations  $(date +%H:%M)"
"$PYTHON" $SCRIPTS/compare_populations.py --families $OUT/families.tsv --genes $OUT/genes.tsv \
    --accessible-cds $OUT/accessible_cds.tsv.gz --windows $OUT/windows.tsv --counts-dir $COUNTS \
    --variants-dir $TASK1/variants --min-bp $MIN_WINDOW_BP --outdir $OUT/populations
echo "finished $(date)"
