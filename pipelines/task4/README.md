# Task 4 – Regional enrichment and family ranking

**Question:** which gene families vary most and least between people, and are they, or
the variation itself, concentrated in particular parts of the genome or populations?

## Layout

```
task4/
├── config.sh                     all paths and settings (the only place with paths)
├── run_task4.sh                  runs steps 1–3 and 5
├── pbs/extract_population.pbs    MetaCentrum job for step 4
├── scripts/                      analysis scripts; they take paths as arguments
└── results/                      outputs (not in git)
```

## Steps

| Step | Script | Output in `results/` |
| --- | --- | --- |
| 1. Common gene set of mini-tasks 1 and 2; rank families by SNV density and by π | `rank_families.py` | `families.tsv`, `genes.tsv` (with the filter each gene failed), `summary.txt`, `accessible_cds.tsv.gz` |
| 2. Are genes of the most and least variable families over-represented on a chromosome arm? | `arm_enrichment.py` | `arm_enrichment.tsv` |
| 3. SNV density in 5 and 10 Mb windows | `window_density.py` | `windows.tsv`, `accessible_cds.bed` (input of step 4) |
| 4. Allele counts per super-population from the VCFs | `extract_chromosome.sh` | `population_counts/` |
| 5. Rankings and windows in AFR, AMR, EAS, EUR and SAS | `compare_populations.py` | `populations/` |

`common.py` holds the functions shared by the Python scripts.

## Definitions

- **Genes used:** in both mini-tasks with the same PANTHER family and CDS length, passing the
  codon check and deletion filter of mini-task 2, with at least 50 % of the CDS accessible in
  the 1000 Genomes Strict mask. Families need at least 3 such genes.
- **SNV density:** segregating biallelic SNVs (0 < AC < AN) per kb of accessible CDS.
- **π:** pooled over the accessible CDS of the family, as in mini-task 2. Step 5 leaves out
  positions with more than one SNV record, so its π differs slightly.
- **Arm enrichment:** observed / expected number of genes from the selected families. The
  hypergeometric p-value (`p_gene_level`) treats genes as independent, which is too optimistic
  because genes of one family often lie side by side. The main result is therefore the
  *family-level test* (`q_family_level`): the same p-value compared with 1,000,000 random sets
  of whole families. Both are corrected with Benjamini–Hochberg over the 156 tests of each
  cutoff (39 arms × 2 rankings × 2 ends). The main analysis takes 15 families from each end;
  10, 20 and 25 show how much the result depends on that choice.
- **Coordinates:** 0-based, half-open (BED) in all output tables.

## Run

1. Run Phase 1, mini-task 1 and mini-task 2 first. `TASK1` in `config.sh` is the output folder
   of mini-task 1.
2. Python 3.10 or newer with `numpy`, `pandas` and `scipy` (1.11 or newer):

   ```bash
   python3 -m venv .venv && .venv/bin/pip install numpy pandas scipy
   ```

3. From the project root, steps 1–3 (about 6 minutes, no VCFs needed):

   ```bash
   PYTHON=.venv/bin/python bash pipelines/task4/run_task4.sh
   ```

4. Step 4 on MetaCentrum:

   ```bash
   qsub -v PROJECT=$PWD pipelines/task4/pbs/extract_population.pbs
   ```

5. When the job has finished, run the command from point 3 again. It now includes step 5.

Steps 1 and 5 stop with an error if their counts do not match mini-tasks 1 and 2.

## Main results

- 9,518 genes in 1,511 families. The two rankings agree broadly (Spearman ρ = 0.72).
- Genes of the 15 most variable families are enriched on chr6p (4.7× by π, q = 0.044; 7.6× by
  SNV density, q = 0.017) and chr21q (18.3× by SNV density, q = 0.017). No arm passes with 10
  or 25 families, and none is enriched for the least variable families.
- SNV density is highest at chr16:80–90 Mb (16.6 per kb, 9.6 overall).
- MHC class II has the highest π in all five super-populations.

## Notes

- Low variation in 500 people does not prove evolutionary conservation.
- Families with little accessible CDS can reach extreme ranks by chance; check `accessible_bp`.
- The family-level test keeps related genes together, but not different families that share
  a gene cluster, such as MHC and histone genes on chr6p.
- Differences between populations are descriptive; differentiation (e.g. FST) is not tested.
