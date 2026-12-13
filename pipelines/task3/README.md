# Task 3 – Population-specific diversity

Question: how does nucleotide diversity (pi) differ between the five
super-populations, and which gene families drive the differences?

## Layout

```
task3/
├── config.sh               all paths and settings (the only place with paths)
├── pbs/run_pi.pbs          MetaCentrum job for compute_pi.py
├── pbs/run_fst.pbs         MetaCentrum job for compute_fst.py
├── scripts/                analysis scripts; they take paths as arguments
├── data/                   accessibility mask (not in git, download below)
└── results/                outputs (not in git)
```

## Steps

| Step | Script | Output in `results/task3/` |
| --- | --- | --- |
| 1. pi per gene family per population (one process per chromosome) | `compute_pi.py` | `family_pi.tsv` + 4 figures |
| 2. Fst per family, overall + 10 population pairs (independent check) | `compute_fst.py` | `family_fst.tsv` |
| 3. Presentation figures from the tables | `plot_heatmap.py`, `plot_distributions.py`, `plot_scatter.py`, `plot_fst.py` | top-15 heatmap, density plot, AFR-vs-EAS scatter, top-15 Fst bar chart |

A gene is used only if at least 50 % of its **canonical-transcript CDS** is
inside the 1000 Genomes Strict accessibility mask (GRCh38) - the same
gene-level mask rule as task 2 (`--min-accessible`, default 0.5). A family
is analysed if it keeps at least 3 usable genes. Biallelic SNVs only; genes
without a canonical CDS fall back to the union of all transcript CDS.

pi is computed per population from allele frequencies
(`2p(1-p) * n/(n-1)`, n = 200 alleles), summed over SNVs and normalized
per kb of CDS. Fst is Nei's G_ST per site; the family value is
`1 - sum(H_S)/sum(H_T)`.

## Run

1. Run Phase 1 first (`scripts/run_pipeline.sh`).
2. Download the 1000 Genomes GRCh38 accessibility mask (Strict) once:

```
mkdir -p ~/projekt_fi/data
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/StrictMask/20160622.allChr.mask.bed -O ~/projekt_fi/data/strict_mask_GRCh38.bed
```

Check the path against `config.sh` (the only place with paths).

3. Pilot on chr22 (sanity check, ~5 min), from the project root:

```
qsub -v PROJECT=$PWD,CHROMS_OVERRIDE=22 pipelines/task3/pbs/run_pi.pbs
qsub -v PROJECT=$PWD,CHROMS_OVERRIDE=22 pipelines/task3/pbs/run_fst.pbs
```

In the log (`run_pi.o*`) you should see the mask summary, the gene-level
filter counts ("genes: kept X/Y, dropped Z", "families after the filter:
N") and "chr22: used ... CDS SNVs".

4. Full runs (~40-60 min):

```
qsub -v PROJECT=$PWD pipelines/task3/pbs/run_pi.pbs
qsub -v PROJECT=$PWD pipelines/task3/pbs/run_fst.pbs
```

Job control: `qstat -u $USER`, cancel with `qdel <job_id>`.

5. Presentation figures from the tables (no pipeline rerun needed):

```
cd pipelines/task3/results/task3
python3 ../../scripts/plot_heatmap.py        # pi_heatmap_top15.png
python3 ../../scripts/plot_distributions.py  # pi_distributions.png
python3 ../../scripts/plot_scatter.py        # pi_scatter_clean.png
python3 ../../scripts/plot_fst.py            # fst_top15.png
```

## Outputs (in `results/task3/`)

| File | Content |
| --- | --- |
| `family_pi.tsv` | 1,524 families x 5 populations (pi per kb of CDS), 1,501 with >= 10 SNVs |
| `family_fst.tsv` | overall Fst + 10 pairwise Fst columns per family |
| `pi_heatmap.png`, `pi_distributions.png`, `pi_ranking.png`, `pi_scatter.png` | figures from `compute_pi.py` |
| `plot_*.py` (4 scripts) | presentation figures from the tables: top-15 heatmap (ranked by pi range), density plot, AFR-vs-EAS scatter, top-15 Fst bar chart |

## Key results

- Mean pi: AFR 0.52 > AMR 0.41 ~ SAS 0.41 > EUR 0.39 > EAS 0.37 per kb
  (serial founder effect); genome-wide pi distributions are nearly identical
  across populations, median pi = 0.37 per kb - differentiation is
  family-specific, not global.
- Immune families are ~15x enriched among the most differentiated families
  (40 % of the top 10 vs 2.8 % overall).
- Strongest population difference: **Statherin** (salivary protein) - pi drops
  fivefold from Africa to East Asia (1.86 vs 0.36).
- Highest absolute pi: **MHC class II** (3.2-4.2 in all populations) - high
  diversity everywhere, and still rank 6 by population difference (range
  1.03): balancing selection plus population-specific alleles.
- Complementary metric: family Fst (Nei's G_ST) agrees on the top families
  (WD40 repeat protein 0.35; TNF receptor 10B AFR-EAS Fst = 0.16) but
  correlates with pi only ~0.2 - the two metrics rank families differently,
  so both are reported.

## Notes

- The accessibility mask matters: genes in duplicated regions map reads
  unreliably and inflate diversity with paralog artefacts. The gene-level
  Strict-mask filter (as in task 2) removes them.
- Family counts differ slightly between tasks because each metric needs its
  own filters: task 1 counts SNVs at accessible positions (1,511 families),
  task 2 additionally applies a codon check and a common-deletions filter
  needed for pi/theta/D (1,512), and task 3 uses the task-2 gene-level mask
  rule without the codon check, which pi does not require (1,524). The
  differences are below 1 % and medians agree across tasks.
- The pi and Fst rankings agree only partially (Spearman ~0.2 for families
  with >= 10 SNVs): they measure different things (within-population diversity
  vs between-population differentiation), which is why both are reported.
