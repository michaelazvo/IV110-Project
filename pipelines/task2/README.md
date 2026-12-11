# Task 2 – Nucleotide composition and diversity per gene family

**Question:** which gene families are highly variable between people, which are
highly conserved, and does DNA composition (GC, CpG) explain the difference?

## Layout

```
task2/
├── config.sh            all paths and settings (the only place with paths)
├── pbs/run_task2.pbs    one MetaCentrum job that runs every step
├── scripts/             analysis scripts; they take paths as arguments
├── exploratory/         first steps (TP53 by hand, whole genes, chr22); not needed to reproduce
├── data/                accessibility mask (not in git, download below)
└── results/             outputs (not in git)
```

## Steps

| Step | Script | Output in `results/` |
| --- | --- | --- |
| 1. Common deletions (SVTYPE=DEL, AF ≥ 1 %) | `make_common_deletions.sh` | `common_deletions.bed` |
| 2. Share of each protein-coding gene inside a deletion | `gene_deletions.py` | `genes_deletions.tsv` |
| 3. Per gene, CDS of the canonical transcript: codon check, GC, GC1–3, CpG obs/exp; biallelic SNVs at accessible bases → π, Watterson's θ, Tajima's D | `gene_table_cds.py` (one process per chromosome) | `genes_cds_all.tsv` |
| 4. Filter genes, pool into PANTHER families with ≥ 3 genes | `family_table_cds.py` | `families_cds.tsv`, `summary_cds.txt`, `families_cds_not_measurable.tsv`, `families_cds_excluded_genes.tsv` |
| 5. Figures and tables | `plot_cds.py`, `plot_final.py` | `figures/` |

A gene is used if it has a PANTHER family, its CDS passes the codon check
(length divisible by 3, ATG start, no internal stop codon), at least 50 % of its
CDS is accessible in the 1000 Genomes Strict mask, and less than 50 % of the gene
lies in a common deletion. Family π and θ are pooled (all differences / all
accessible bases); Tajima's D, GC and CpG obs/exp are means of the member genes.

## Run

1. Run Phase 1 first (`scripts/run_pipeline.sh`).
2. Download the 1000 Genomes GRCh38 accessibility mask (Strict) into
   `pipelines/task2/data/20160622.allChr.mask.bed`. It is on the 1000 Genomes FTP under
   `data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/StrictMask/`
   (`PilotMask/` holds the less strict version; switch with `MASK` in `config.sh`).
3. From the project root:

   ```bash
   qsub -v PROJECT=$PWD pipelines/task2/pbs/run_task2.pbs
   ```

Needs `samtools` and `bcftools` (MetaCentrum modules; the `bcftools` module brings
Python 3.7 with numpy and matplotlib). The whole genome takes about 10 minutes with 4 CPUs.

## Notes

- Diversity is computed over all 500 individuals together.
- Only biallelic SNVs are used. Families that vary mostly in copy number lose genes
  to the mask (e.g. HLA-DRB1, -DQA1, -DQB1), so their diversity is underestimated.
