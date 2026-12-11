# IV110 Group 3 – Population genomics of human gene families: data pipeline

Reproducible preparation of everything the four mini-tasks need: variants of
500 unrelated 1000 Genomes individuals (100 per super-population) and one
annotation table that links every gene to its PANTHER family, sequence
properties and genomic position.

## Run

On a MetaCentrum frontend (e.g. `skirit`):

```bash
bash /storage/brno2/home/dusky_v/iv110-shared/scripts/run_pipeline.sh
```

The script submits PBS jobs and returns. Anything already done is skipped,
so the same command builds the project from scratch or only fills in what is
missing. It refuses to start while `iv110_*` jobs are queued or running.

```
variants    download.pbs ──▶ extract_samples.pbs ──▶ qc_and_plots.pbs
            raw 1kGP VCFs     sample selection        bcftools stats,
            (~31 GB)          + subset to 500         summary tables,
                              + AF/MAF per pop        figures

annotation  annotation.pbs   (runs in parallel with the variants branch)
            GENCODE, HGNC, PANTHER, GRCh38, cytobands
            → gene table → families → chr1–22 → extended table
```

| Option | Effect |
|---|---|
| `FORCE_ANNOTATION=1` | rebuild all annotation steps |
| `FORCE_QC=1` | redo QC + figures |
| `ALLOW_CONCURRENT=1` | submit even if iv110 jobs are already in the queue |

Example: `FORCE_QC=1 bash scripts/run_pipeline.sh`

## Outputs for the mini-tasks

| What | Where |
|---|---|
| Variants, 500 individuals, chr1–22 | `data/processed/500samples/chr{1..22}_500samples.vcf.gz` (+ `.tbi`) |
| Allele frequencies | INFO `AF`, `MAF`, `AC`, `AN` (all 500) and `AF_AFR`, `MAF_AFR`, `AC_AFR`, … per super-population (AFR, AMR, EAS, EUR, SAS) |
| Sample metadata | `metadata/selected_metadata_500samples.tsv` (sample, pop, super_pop, sex) |
| **Annotation table (input for all mini-tasks)** | `data/annotations/master_annotation_table_extended.tsv` |
| Family summary | `data/annotations/gene_families_summary.tsv` |
| Gene coordinates | `data/annotations/genes_autosomes.bed`, `genes_autosomes_protein_coding.bed` (0-based BED6) |
| Reference genome | `data/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa` |
| QC | `qc/500samples/`, `results/figures/500samples/` |

Quick start for a mini-task, e.g. variants of one gene with population MAFs:

```bash
module load bcftools
bcftools view -R <(awk '$5=="TP53"' data/annotations/genes_autosomes.bed) \
    data/processed/500samples/chr17_500samples.vcf.gz \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%MAF\t%MAF_AFR\t%MAF_EUR\n'
```

### Annotation table columns

Original columns: `gene_id`, `gene_id_base`, `gene_name`, `chromosome`,
`start`, `end` (1-based, inclusive), `strand`, `gene_type`, `hgnc_id`,
`family_id`, `family_name`, `subfamily_ids` (PANTHER), `mapping_status`.

Added:

| Column | Meaning | Mainly for mini-task |
|---|---|---|
| `gene_length` | gene span (bp) | 1 (variants per kb) |
| `canonical_transcript_id`, `exon_count`, `transcript_length` | Ensembl canonical transcript | 1, 2 |
| `cds_length` | coding length of the canonical transcript (0 = non-coding) | 1, 2 |
| `gc_gene`, `gc_cds` | GC fraction of the gene span / canonical CDS (N excluded) | 2 |
| `n_fraction_gene` | share of unresolved (N) bases | 2 (QC) |
| `hgnc_gene_group` | HGNC gene group(s), `\|`-separated | all (cross-check) |
| `family_size` | genes of the same PANTHER family in the table | all |
| `cytoband`, `arm` | band of the gene midpoint, p/q | 4 |
| `distance_to_centromere`, `distance_to_telomere`, `relative_position` | genomic position context | 4 |

Per-population allele frequencies are per variant, so they live in the VCF
INFO fields, not in the gene table.

### Annotation numbers (GENCODE v50)

| | All chromosomes | Autosomes (chr1–22) |
|---|---|---|
| Genes | 78,733 | 75,066 |
| Protein-coding genes | 20,107 | 19,166 |
| Protein-coding with PANTHER family | 18,775 (93.38%) | 17,967 (93.74%) |

Removed from the autosome table: chrX 2,958, chrY 672, chrM 37 genes.

## Design decisions

- **Autosomes only (chr1–22).** chrX is excluded by team decision (males carry
  one copy, which needs sex-aware allele counting). `CHROMS` in `config.sh`;
  append ` X` to include it.
- **PANTHER is the primary family source** (phylogeny-based, one family per
  gene); HGNC gene groups are kept as a curated cross-check (can be domains or
  functional groups, 0–n per gene). Genes are joined GENCODE → HGNC (Ensembl
  ID) → PANTHER (HGNC ID).
- **Unrelated individuals only:** samples are drawn from the 2,504-sample
  phase 3 panel; trio children and other relatives (698) are excluded.
- **Balanced selection:** 100 per super-population, spread evenly over
  populations (AFR 7 populations → 14–15 each, AMR 4 → 25, others 5 → 20).
  Fixed seed (`SEED=42`). The original 100 samples are included
  (`KEEP_PREVIOUS=1`); all 100 turned out to be unrelated, so earlier results
  are a subset of the new ones. Sex is balanced (47–53% female per
  super-population).
- **Monomorphic sites removed** (`FILTER_MONOMORPHIC=1`): sites where none of
  the 500 carries an ALT allele are dropped and absent ALT alleles trimmed.
  Variant counts are therefore not comparable with the first 100-sample run.
- **Frequencies recomputed for the subset:** the raw INFO AF describes all
  3,202 people; `bcftools +fill-tags` recomputes it for the 500 and per
  super-population.
- **Reference:** the same GRCh38 build the 1kGP high-coverage data were
  aligned to.

## Steps in detail

| Branch | Script | Does |
|---|---|---|
| variants | `download.pbs` → `download_genomes.sh` | raw 1kGP phased VCFs (only if missing) |
| | `extract_samples.pbs` → `select_samples.sh/.py` | download 1kGP panel, select 500 (only if no list yet) |
| | → `extract_samples.sh` | subset, drop monomorphic, AF/MAF overall + per population; chromosomes in parallel |
| | → `validate_extraction.sh` | sample set, index and AF tags for every chromosome |
| | `qc_and_plots.pbs` → `run_qc.sh` | `bcftools stats` per chromosome |
| | → `summarize_qc.py`, `plot_tstv.py`, `plot_qc.py` | summary tables, Ts/Tv, figures |
| annotation | `annotation.pbs` → `download_gencode.sh`, `download_hgnc.sh`, `download_panther.sh`, `download_reference.sh` | inputs (only if missing) |
| | → `prepare_gencode.py` | GENCODE GTF → gene table |
| | → `map_gene_families.py`, `validate_gene_families.py` | HGNC + PANTHER families |
| | → `filter_annotation_autosomes.py`, `validate_annotations.py` | chr1–22 only |
| | → `extend_annotation.py` | extended table, family summary, BED files |

Inside `annotation.pbs` every step runs only if its output is missing or older
than one of its inputs (like `make`), so updating e.g. the HGNC file rebuilds
only the steps that depend on it.

## Configuration

`scripts/config.sh` (variants) and `scripts/config_annotation.sh`
(annotation; sources `config.sh`):

| Variable | Default | Meaning |
|---|---|---|
| `N_PER_SUPERPOP` | 100 | individuals per super-population |
| `CHROMS` | 1–22 | chromosomes to process |
| `SEED` | 42 | random seed for the selection |
| `KEEP_PREVIOUS` | 1 | keep the original 100 samples in the selection |
| `FILTER_MONOMORPHIC` | 1 | drop sites without an ALT allele in the subset |
| `PARALLEL` | 4 | chromosomes processed at the same time |
| `PYTHON` | (auto) | Python with numpy + matplotlib, if auto-detection fails |

All variant outputs are named `*_${N_SAMPLES}samples`, so selections of
different sizes never overwrite each other.

## Running one step by hand

```bash
source /storage/brno2/home/dusky_v/iv110-shared/scripts/config_annotation.sh
python3 "$PROJECT/scripts/summarize_qc.py"      # Python steps need the config
qsub "$PROJECT/scripts/qc_and_plots.pbs"         # one PBS stage on its own
```

Re-running is safe: finished chromosomes are skipped, and partially written
files carry a `.tmp` suffix, so they never look finished.

## Checking progress

```bash
qstat -u $USER                                   # Q queued, R running, H held
tail -f /storage/brno2/home/dusky_v/iv110-shared/logs/extract_500samples.log
tail -f /storage/brno2/home/dusky_v/iv110-shared/logs/annotation.log
cat /storage/brno2/home/dusky_v/iv110-shared/metadata/selection_summary_500samples.txt
cat /storage/brno2/home/dusky_v/iv110-shared/qc/500samples/genome_tstv_summary.tsv
cat /storage/brno2/home/dusky_v/iv110-shared/qc/annotation_extended_summary.txt
```
