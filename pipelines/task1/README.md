# IV110 Group 3 - mini-task 1: variant density and MAF distribution per gene family

How much genetic variation does each PANTHER gene family carry in its **coding sequence (CDS)**, and how rare or common are its variants? Input: the shared data of Phase 1 (500 unrelated 1000 Genomes individuals, 100 per super-population, chr1-22, GRCh38; annotation table with PANTHER families).

## Layout

```
task1/
├── config.sh            all paths and settings (the only place with paths)
├── pbs/run_task1.pbs    one MetaCentrum job that runs every step
├── scripts/             analysis scripts (take paths as arguments)
├── tests/run_tests.py   21 checks on synthetic data, no cluster needed
├── results_snapshot/    key numbers, tables and figures of the submitted run
└── results/             outputs of a run (not in git)
```

## Steps

| Step | Script | Output in `results/` |
|---|---|---|
| 0 | `gene_list_from_task2.py` | `gene_list_task2.txt`: the genes mini-task 2 uses (its rules applied to its result tables) |
| 1 | `01_prepare_genes.py` | `genes/selected_genes.tsv`, `cds_intervals.tsv` (accessible CDS), `cds_regions.bed`, `filter_report.tsv`, `mask_report.tsv` |
| 2 | `02_extract_variants.sh` | `variants/chrN.snv.tsv.gz`: biallelic SNVs in the accessible CDS (bcftools, one chromosome per process) |
| 3 | `03_count_variants.py` | `results/gene_counts.tsv`, `sfs.tsv`, `chrom_summary.tsv` |
| 4 | `04_family_summary.py` | `results/family_summary.tsv` (density, MAF classes, pi, theta_W per family) |
| 5 | `05_plots.py` | `figures/F1` - `F5` |
| 6 | `06_qc_literature.py`, `08_summary.py` | `qc_literature.txt`, `summary.md` (key numbers, tables for slides) |
| 7 | `compare_with_task2.py` | `comparison_task2.txt`: gene-level comparison with mini-task 2 |

## Run

1. Run Phase 1 and mini-task 2 first (`scripts/run_pipeline.sh`; `pipelines/task2/pbs/run_task2.pbs`). Mini-task 1 reads the Phase 1 data, the accessibility mask `pipelines/task2/data/20160622.allChr.mask.bed` and, if present, the results of mini-task 2 (`pipelines/task2/results/`).
2. Needs `bcftools` (module) and Python with pandas, numpy, matplotlib. The `bcftools` module brings Python 3.7 with numpy and matplotlib; pandas comes from a virtual environment: `python3 -m venv --system-site-packages ~/venv_iv110 && source ~/venv_iv110/bin/activate && pip install --upgrade pip pandas`.
3. From the project root:

```bash
qsub -v PROJECT=$PWD,VENV=<path of the venv> pipelines/task1/pbs/run_task1.pbs
```

Test on one chromosome: add `,CHROMS=21,OUT=$PWD/pipelines/task1/results_test`. Settings (environment variables, defaults in `config.sh`):

| Variable | Effect |
|---|---|
| `MASK=<bed>` / `MASK=none` | accessibility mask (default: the one of mini-task 2) / no mask |
| `MIN_ACCESSIBLE=0.5` | keep genes with at least this fraction of the CDS accessible |
| `USE_TASK2_GENES=1` | analyse the genes of mini-task 2 when its results exist |
| `GENE_LIST`, `EXCLUDE_GENES` | own gene lists (one `gene_id` per line) |
| `OUT=<dir>` | output folder (default `results/`) |
| `FORCE=1` | repeat finished chromosomes of step 2 |

Without a cluster, a finished unmasked run can be masked on a laptop: `RUN=<out> MASK=<bed> OUT=<new> bash scripts/run_offline.sh`. Tests: `python3 tests/run_tests.py`.

## Design decisions (and why)

- **CDS only, canonical transcript.** The CDS is under stronger selection than introns, and one Ensembl canonical transcript per gene gives a comparable length (agreed with the course teacher). The CDS length from the GTF equals `cds_length` of the annotation table for all selected genes.
- **Filters of the team:** protein-coding, `mapping_status = matched`, N-fraction < 0.05, families of at least 3 genes (checked again after every other filter, because genes can drop out), biallelic SNVs only (`bcftools view -v snps -m2 -M2`), rare = MAF < 1 %, common = MAF >= 5 %.
- **MAF from `AC`/`AN`.** The minor allele count is exact (integer); INFO/MAF is only cross-checked. With 500 people AN = 1,000, so a singleton has MAF 0.1 % and "rare" means fewer than 10 copies.
- **Density per kb, pooled.** Family density = total SNVs / total CDS length, so long genes weigh more than short ones (a mean of per-gene densities would let a tiny gene count as much as a long one). The spread of gene densities within a family is kept as well.
- **Accessibility mask (optional).** Short reads cannot be placed uniquely in duplicated regions, so variant calls there are unreliable. The mask removes those parts of the CDS; the CDS length in the denominator shrinks accordingly, otherwise the density would be too low.
- **Missing values** (`NA` in the annotation, `.` in the VCF) are skipped and counted, never replaced.
- **Neutral reference.** The folded SFS expected for a constant-size population is proportional to 1/i + 1/(N-i) for minor allele count i out of N = 1,000 alleles; about 38 % of variants have MAF < 1 % under this model.

## Methods and literature

| Choice | Why | Source |
|---|---|---|
| nucleotide diversity pi, per site `n/(n-1) * 2p(1-p)` | unbiased estimate of the mean pairwise difference | Nei & Li 1979 (PNAS 76:5269); Tajima 1983 (Genetics 105:437) |
| Watterson's theta = S / a_n, a_n = sum 1/i | segregating sites per kb give a cross-check with mini-task 2 | Watterson 1975 (Theor Popul Biol 7:256) |
| expected neutral spectrum | reference curve in the SFS figure | Fu 1995 (Theor Popul Biol 48:172) |
| excess of rare variants in coding sequence | purifying selection and recent explosive growth of the human population | Keinan & Clark 2012 (Science 336:740); Fu et al. 2013 (Nature 493:216) |
| Ts/Tv about 3 in coding SNVs, 2.0-2.1 genome-wide | quality check of the SNV set (step 6) | Bainbridge et al. 2011, as cited in PMC4308666 |
| rare share lower than in the full cohort | 47.6 % singletons and 37.5 % rare in the 3,202-sample data (all variants, genome-wide); with 500 people fewer rare variants are seen | Byrska-Bishop et al. 2022 (Cell 185:3426) |
| accessibility mask | variant calls in duplicated or low-mappability regions are unreliable | 1000 Genomes Consortium 2015 (Nature 526:68) and the GRCh38 accessibility masks (internationalgenome.org) |
| caution for KIR/LILR | highly polymorphic and mutually similar genes; short reads align ambiguously | Marin et al. 2021, PING (PMC8360517); Frontiers in Immunology 2024 (doi:10.3389/fimmu.2024.1494995) |
| tools | bcftools; PANTHER; GENCODE v50 | Danecek et al. 2021 (GigaScience 10:giab008); Thomas et al. 2022 (Protein Sci 31:8); gencodegenes.org |

Please check the exact bibliographic details before submission.

## Validation

| Check | Status |
|---|---|
| CDS length from the GTF equals the annotation table for all selected genes (match 1.000) | verified on the real data |
| genes over chr1-22 add up to the filtered 10,875; AN = 1,000; no variant with missing AC/AN | verified on the real data |
| counting equals a brute-force count; MAF classes at the boundaries (AC 9 / 10 / 49 / 50); pi and theta_W equal the analytical values; mask equals a base-pair level mask; 50 % rule; gene lists; NA handling; offline mask equals the full masked run; Ts/Tv function | verified by `tests/run_tests.py` (21 checks, synthetic data) |
| theta_W implied by the median density (1.25 per kb) agrees with mini-task 2 (median 1.2) | verified (unmasked run) |
| share of rare variants lower than in the 3,202-sample cohort (75.1 % vs 85.1 %) | consistent in direction (different sample size, CDS only) |
| Ts/Tv of the CDS SNVs close to 3 | **pending**: step 6 not yet run on the real data |
| gene-level agreement with mini-task 2 (SNV count, accessible bases, pi, theta must be identical) | verified on synthetic data; **pending** on the real data (step 7 of the job writes `comparison_task2.txt`) |
| run with the accessibility mask and the gene set of mini-task 2 | **pending** until the job has run on the cluster |

## Results of the submitted run (without the mask)

See `results_snapshot/`: `key_numbers.md`, `top_bottom_families.tsv`, `figures/F1-F5`. In short: 203,984 SNVs in 10,875 genes of 1,632 families; median density 9.38 SNVs per kb; 75.1 % of the SNVs are rare. The most variable family is the KIR/LILR cluster on chr19 (34.1 SNVs per kb), the most conserved are chromobox, RING box and polycomb proteins (1.8 - 2.9). Density does not depend on family size (Spearman rho 0.01 and 0.12), but the spread is larger than counting noise alone.

## Limitations

- The accessibility mask used in mini-tasks 2 and 3 is not applied in the submitted results; duplicated loci such as KIR/LILR may contain false variants.
- The 10 most conserved families hold only 82 SNVs (about 265 expected at the median density), so the MAF composition of the extreme families (F5) is not reliable.
- Numbers of families differ between mini-tasks (1,632 here; 1,659 and 1,512 elsewhere) because of different filter orders and the mask; a common gene list removes this difference.
