# IV110 Group 3 - mini-task 1: variant density and MAF distribution per gene family

How much genetic variation does each PANTHER gene family carry in its **coding sequence (CDS)**, and how rare or common are its variants? 
Input: the shared data of Phase 1 (500 unrelated 1000 Genomes individuals, 100 per super-population, chr1-22, GRCh38; annotation table with PANTHER families).

The pipeline runs on its own from the Phase 1 data and the public accessibility mask. Using the gene set of mini-task 2 is an optional bonus (see below).

## Layout

```
task1/
├── config.sh            all paths and settings (the only place with paths)
├── pbs/run_task1.pbs    one MetaCentrum job that runs every step
├── scripts/             analysis scripts (take paths as arguments)
├── tests/run_tests.py   21 checks on synthetic data, no cluster needed
└── results/             outputs of a run (not in git)
```

## Steps

| Step | Script | Output in `results/` |
|---|---|---|
| 1 | `01_prepare_genes.py` | `genes/selected_genes.tsv`, `cds_intervals.tsv` (accessible CDS), `cds_regions.bed`, `filter_report.tsv`, `mask_report.tsv` |
| 2 | `02_extract_variants.sh` | `variants/chrN.snv.tsv.gz`: biallelic SNVs in the accessible CDS (bcftools, one chromosome per process) |
| 3 | `03_count_variants.py` | `results/gene_counts.tsv`, `sfs.tsv`, `chrom_summary.tsv` |
| 4 | `04_family_summary.py` | `results/family_summary.tsv` (density, MAF classes, pi, theta_W per family) |
| 5 | `05_plots.py` | `figures/F1` - `F5` |
| 6 | `06_qc_literature.py`, `08_summary.py` | `qc_literature.txt`, `summary.md` (key numbers, tables for slides) |

`common.py` holds the shared MAF bins. `07_mask_offline.py` and `run_offline.sh` apply the mask to a finished unmasked run without a cluster.

## Run

All commands are run from the project root.

1. Run Phase 1 first (`scripts/run_pipeline.sh`).
2. Download the 1000 Genomes GRCh38 strict accessibility mask:

```bash
wget -P data http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/StrictMask/20160622.allChr.mask.bed
```

3. Needs `bcftools` (module) and Python with pandas, numpy, matplotlib. Create the environment once:

```bash
module load bcftools
python3 -m venv --system-site-packages ~/venv_iv110
source ~/venv_iv110/bin/activate
pip install --upgrade pip pandas
```

4. Submit the job:

```bash
qsub -v PROJECT=$PWD,VENV=$HOME/venv_iv110,MASK=$PWD/data/20160622.allChr.mask.bed,USE_TASK2_GENES=0 pipelines/task1/pbs/run_task1.pbs
```

Test on one chromosome: add `,CHROMS=21,OUT=$PWD/pipelines/task1/results_test`. Settings (environment variables, defaults in `config.sh`):

| Variable | Effect |
|---|---|
| `MASK=<bed>` / `MASK=none` | accessibility mask / no mask |
| `MIN_ACCESSIBLE=0.5` | keep genes with at least this fraction of the CDS accessible |
| `GENE_LIST`, `EXCLUDE_GENES` | own gene lists (one `gene_id` per line) |
| `USE_TASK2_GENES` | `0` = own gene set; `1` = gene set of mini-task 2 when its results exist |
| `OUT=<dir>` | output folder (default `results/`) |
| `FORCE=1` | repeat finished chromosomes of step 2 |

Tests: `python3 pipelines/task1/tests/run_tests.py`.

## Bonus: same genes as mini-task 2

To compare the mini-tasks on exactly the same genes, run mini-task 2 first and set `USE_TASK2_GENES=1`. This adds two steps: `gene_list_from_task2.py` builds the gene list (adding the codon check and common-deletion filter of mini-task 2), and `compare_with_task2.py` compares the results gene by gene (`comparison_task2.txt`).


## Design decisions (and why)

- **CDS only, canonical transcript.** The CDS is under stronger selection than introns, and one Ensembl canonical transcript per gene gives a comparable length (agreed with the course teacher). The CDS length from the GTF equals `cds_length` of the annotation table for all selected genes.
- **Filters:** protein-coding, `mapping_status = matched`, N-fraction < 0.05, families of at least 3 genes (checked again after every other filter, because genes can drop out), biallelic SNVs only (`bcftools view -v snps -m2 -M2`), rare = MAF < 1 %, common = MAF >= 5 %.
- **MAF from `AC`/`AN`.** The minor allele count is exact (integer); INFO/MAF is only cross-checked. With 500 people AN = 1,000, so a singleton has MAF 0.1 % and "rare" means fewer than 10 copies.
- **Density per kb, pooled.** Family density = total SNVs / total CDS length, so long genes weigh more than short ones (a mean of per-gene densities would let a tiny gene count as much as a long one). The spread of gene densities within a family is kept as well.
- **Accessibility mask.** Short reads cannot be placed uniquely in duplicated regions, so variant calls there are unreliable. The mask removes those parts of the CDS; the CDS length in the denominator shrinks accordingly, otherwise the density would be too low.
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


## Validation

| Check | Status |
|---|---|
| CDS length from the GTF equals the annotation table for all selected genes (match 1.000) | verified on the real data |
| AN = 1,000; no variant with missing AC/AN | verified on the real data |
| counting equals a brute-force count; MAF classes at the boundaries (AC 9 / 10 / 49 / 50); pi and theta_W equal the analytical values; mask equals a base-pair level mask; 50 % rule; gene lists; NA handling; offline mask equals the full masked run; Ts/Tv function | verified by `tests/run_tests.py` (21 checks, synthetic data) |
| Ts/Tv of the CDS SNVs close to 3 | verified on the real data: 3.33 |
| share of rare variants lower than in the 3,202-sample cohort (76.0 % vs 85.1 %) | consistent in direction (different sample size, CDS only) |


## Results of the submitted run

These are the numbers of the presentation: strict mask, with the bonus gene set (`USE_TASK2_GENES=1`). A run on the own gene set (`USE_TASK2_GENES=0`) keeps a somewhat different set of genes, so its numbers differ.

165,602 SNVs in 9,518 genes of 1,511 families; median density 9.23 SNVs per kb (range 2.19 - 31.56); 76.0 % of the SNVs are rare, 11.7 % low-frequency and 12.3 % common; 72 genes have no SNV. The most variable families are cystatin, statherin and glycosyltransferase-related; the most conserved are RING box, polycomb group RING finger and LIN-7 homolog. Density does not depend on family size (Spearman rho -0.01 and 0.09), but the spread is larger than counting noise alone.


## Limitations
- Short reads map poorly in duplicated regions; the mask removes much of this, but not necessarily all.
- Families with very few SNVs have a noisy MAF composition.
- Only biallelic SNVs in the canonical CDS are analysed (no indels or non-coding variants).
- Short reads map poorly in duplicated regions; the mask removes much of this, but not necessarily all.
- Families with very few SNVs have a noisy MAF composition.
- Only biallelic SNVs in the canonical CDS are analysed (no indels or non-coding variants).
