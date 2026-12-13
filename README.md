# Population Genomics of Human Gene Families

IV110 (FI MU), Group 3.

**Question:** which human gene families vary most between people, and which are
most conserved?

All analyses use high-coverage, phased 1000 Genomes data for 500 unrelated
individuals (100 per super-population: AFR, AMR, EAS, EUR, SAS), chromosomes 1–22,
together with GENCODE v50 genes and PANTHER gene families. Everything runs on
MetaCentrum (PBS) with `bcftools`, `samtools` and Python.

## Requirements

- Linux HPC cluster with the PBS scheduler (`qsub`); developed on
  [MetaCentrum](https://metavo.metacentrum.cz). Without PBS the `.sh` and `.py`
  scripts can be run directly, but the `.pbs` files will not work as they are.
- `bcftools` and `samtools` 1.14 (on MetaCentrum: `module load bcftools samtools`)
- Python 3.7 or newer with `numpy` and `matplotlib` (on MetaCentrum this comes with
  the `bcftools` module). Mini-task 4 needs Python 3.10 or newer with `pandas` and
  `scipy`, see `pipelines/task4/README.md`
- Internet access for the downloads (1000 Genomes, GENCODE, HGNC, PANTHER, GRCh38)
- Disk space: several tens of GB (the raw 1000 Genomes VCFs alone take ~31 GB)

## Repository layout

```
scripts/            Phase 1: shared data preparation (see scripts/README.md)
pipelines/task1/    Mini-task 1 – Variant density
pipelines/task2/    Mini-task 2 – Nucleotide composition and diversity
pipelines/task3/    Mini-task 3 – Population diversity
pipelines/task4/    Mini-task 4 – Regional enrichment
```

Data, results and environments are not part of the repository; each part says
how to download or create what it needs.

## Phase 1 – shared data

Two branches run in parallel:

- **Variants:** download the 1000 Genomes VCFs → select 500 unrelated individuals
  (stratified random sample, fixed seed) → extract them, remove monomorphic sites
  and recompute allele frequencies overall and per super-population → quality control.
- **Annotation:** download GENCODE, HGNC, PANTHER and the GRCh38 reference → gene
  table linked to PANTHER families → autosomes only → extra columns (canonical
  transcript, CDS length, GC, position on the chromosome).

Run from the project root:

```bash
bash scripts/run_pipeline.sh
```

It submits the PBS jobs and skips steps that are already finished.
Output: 45.1 M variants (38.1 M SNVs, 7.0 M indels), 19,166 protein-coding genes,
7,357 PANTHER families.

## Shared decisions

- coding sequence (CDS) of the canonical transcript
- protein-coding genes with a PANTHER family; families with ≥ 3 genes
- biallelic SNVs; rare variants MAF < 1 %, common MAF ≥ 5 %
- values per kb of CDS
- only positions in the 1000 Genomes Strict accessibility mask (short reads cannot
  be mapped reliably in duplicated regions)
- chromosome X excluded

## Mini-tasks

Each mini-task has its own folder with a README that describes its question,
inputs, how to run it and its outputs. Run Phase 1 first.
