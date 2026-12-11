# Data dictionary – IV110 Group 3

What every column of the shared data means, why it is there, and which
mini-task needs it.

**Mini-tasks**

| # | Mini-task |
|---|---|
| **1** | Variant density analysis (variants per gene family, MAF distributions) |
| **2** | Nucleotide composition and diversity metrics per gene family |
| **3** | Population-specific diversity comparisons across the 5 super-populations |
| **4** | Regional enrichment + ranking of most variable vs. most conserved families |

**Conventions (all files)**

- Missing value: `NA`. Multiple values: `|` (HGNC groups) or `;` (IDs).
- Coordinates in the TSV tables are **1-based, inclusive** (like GENCODE/VCF).
  BED files are **0-based, half-open** (BED standard), so BED `start` = table `start − 1`.
- Genome build: **GRCh38**. Chromosomes: **chr1–chr22 only** (chrX, chrY, chrM excluded).
- Fractions (GC, N) are 0–1 with 4 decimals.

---

## 1. Gene annotation table

`data/annotations/master_annotation_table_extended.tsv`, **one row per gene**,
75,066 genes (19,166 protein-coding), **28 columns**. This is the main input for
all mini-tasks.

### A. Identity and location (from GENCODE v50)

| # | Column | Type | Meaning | Why we need it | 1 | 2 | 3 | 4 |
|---|---|---|---|---|:-:|:-:|:-:|:-:|
| 1 | `gene_id` | text | Ensembl gene ID with version, e.g. `ENSG00000141510.x` (x = version) | Unique key of the row; joins with GENCODE | ● | ● | ● | ● |
| 2 | `gene_id_base` | text | Ensembl ID without version | Joins with HGNC, PANTHER and other databases, which use unversioned IDs | ○ | ○ | ○ | ○ |
| 3 | `gene_name` | text | Gene symbol, e.g. `TP53` | Human-readable labels in tables and figures | ● | ● | ● | ● |
| 4 | `chromosome` | text | `chr1` … `chr22` | Which VCF to read; regional analysis | ● | ● | ● | ● |
| 5 | `start` | int | First base of the gene (1-based) | Assign variants to genes; extract sequence | ● | ● | ● | ● |
| 6 | `end` | int | Last base of the gene (inclusive) | As above | ● | ● | ● | ● |
| 7 | `strand` | `+`/`−` | Strand the gene is read from | Needed to read codons correctly (GC3, synonymous vs. non-synonymous) | | ● | | |
| 8 | `gene_type` | text | `protein_coding`, `lncRNA`, pseudogene types… | **Main filter**: families exist only for protein-coding genes | ● | ● | ● | ● |

### B. Gene families (HGNC + PANTHER)

| # | Column | Type | Meaning | Why we need it | 1 | 2 | 3 | 4 |
|---|---|---|---|---|:-:|:-:|:-:|:-:|
| 9 | `hgnc_id` | text | HGNC ID(s), e.g. `HGNC:11998`; `;` if several | Link between GENCODE and PANTHER (the join goes through it) | ○ | ○ | ○ | ○ |
| 10 | `family_id` | text | PANTHER family, e.g. `PTHR11447` | **The grouping unit of the whole project**: every per-family statistic groups by this | ● | ● | ● | ● |
| 11 | `family_name` | text | PANTHER family name, e.g. *Cellular tumor antigen p53*; some are *FAMILY NOT NAMED* | Labels in results and figures | ● | ● | ● | ● |
| 12 | `subfamily_ids` | text | PANTHER subfamily, `PTHR…:SF…` | Finer split of large families if needed | ○ | ○ | ○ | ○ |
| 13 | `mapping_status` | text | `matched` (has a PANTHER family) / `unmatched` | Filter: analyse only `matched` genes; report how many were lost | ● | ● | ● | ● |
| 14 | `hgnc_gene_group` | text | HGNC curated group(s), `\|`-separated; can be a domain or function, not only a family | Cross-check and alternative grouping; interpretation of results (e.g. "zinc fingers C2H2-type") | ○ | ○ | ○ | ● |
| 15 | `family_size` | int | Number of genes in this table with the same `family_id` (1 = singleton) | **Filter for reliable statistics** (agree on e.g. ≥ 3); normalisation; large families = recent duplications | ● | ● | ● | ● |

### C. Gene structure (Ensembl canonical transcript)

A gene has many transcripts (splice variants). The *canonical* one is Ensembl's
single representative transcript, so every gene gets exactly one comparable
structure.

| # | Column | Type | Meaning | Why we need it | 1 | 2 | 3 | 4 |
|---|---|---|---|---|:-:|:-:|:-:|:-:|
| 16 | `gene_length` | int | `end − start + 1`: whole gene incl. introns (bp) | **Denominator** for variants per kb and diversity per site; long genes collect more variants just by size | ● | ● | ● | ● |
| 17 | `canonical_transcript_id` | text | Ensembl transcript ID, e.g. `ENST…` | Which transcript defined the CDS/exon numbers; reproducibility | ○ | ● | | |
| 18 | `exon_count` | int | Exons in the canonical transcript | Gene structure descriptor; covariate | | ○ | | ○ |
| 19 | `transcript_length` | int | Sum of exon lengths = mature RNA (bp) | Denominator for exonic variants | ○ | ○ | | |
| 20 | `cds_length` | int | Coding sequence length (bp); 0 = non-coding | **Denominator for coding variants**; coding regions are under stronger selection than introns, so they are analysed separately | ● | ● | ● | ● |

### D. Sequence composition (from the GRCh38 reference)

| # | Column | Type | Meaning | Why we need it | 1 | 2 | 3 | 4 |
|---|---|---|---|---|:-:|:-:|:-:|:-:|
| 21 | `gc_gene` | 0–1 | G+C proportion in the whole gene span (N excluded); genome average ~0.41 | **Core composition metric**; GC-rich DNA mutates differently, so it is a covariate when comparing variability | ○ | ● | | ● |
| 22 | `gc_cds` | 0–1 | G+C proportion in the canonical CDS; `NA` if non-coding; average ~0.53 | Composition of the coding part; relates to codon usage | | ● | | ○ |
| 23 | `n_fraction_gene` | 0–1 | Share of unresolved (N) bases in the gene | **Quality filter**: genes in unassembled regions have artificially low diversity; usually 0 | ● | ● | ○ | ○ |

### E. Genomic position (from UCSC cytobands)

| # | Column | Type | Meaning | Why we need it | 1 | 2 | 3 | 4 |
|---|---|---|---|---|:-:|:-:|:-:|:-:|
| 24 | `cytoband` | text | Band of the gene midpoint, e.g. `17p13.1` | **Regional enrichment**: are variable/conserved families concentrated in certain bands? | | | | ● |
| 25 | `arm` | `p`/`q` | Short (p) or long (q) chromosome arm | Coarse regional grouping | | | | ● |
| 26 | `distance_to_centromere` | int | bp to the centromere; 0 = overlaps it | Pericentromeric regions are repeat-rich and duplicated, with different variability | | | | ● |
| 27 | `distance_to_telomere` | int | bp to the nearer chromosome end | Subtelomeric regions have high recombination and many duplicated families | | ○ | | ● |
| 28 | `relative_position` | 0–1 | Gene midpoint ÷ chromosome length (0 = p-end, 1 = q-end) | Compare positions across chromosomes of different length; plotting along chromosomes | | | | ● |

● main use  ○ useful / optional

---

## 2. Family summary table

`data/annotations/gene_families_summary.tsv`, **one row per PANTHER family**,
7,375 families (4,356 singletons, largest 159 genes), sorted by size.

| Column | Meaning | Why we need it | 1 | 2 | 3 | 4 |
|---|---|---|:-:|:-:|:-:|:-:|
| `family_id`, `family_name` | PANTHER family | Join key with the gene table | ● | ● | ● | ● |
| `n_genes` | Number of member genes | Choosing families for analysis (size threshold) | ● | ● | ● | ● |
| `n_chromosomes`, `chromosomes` | On how many / which chromosomes the members are | Many genes on 1 chromosome = **tandem cluster** (regional effect) vs. dispersed family | | | | ● |
| `total_gene_length` | Sum of member gene lengths | Family-level denominator for variants per kb / diversity per site | ● | ● | ● | ● |
| `total_cds_length` | Sum of member CDS lengths | As above, for coding variants | ● | ● | ● | ● |
| `mean_gc_cds` | Mean coding GC of members | Quick composition overview | | ● | | ○ |
| `genes` | Member gene names | Interpretation, examples in the presentation | ○ | ○ | ○ | ● |

---

## 3. Variant files (VCF)

`data/processed/500samples/chr{1..22}_500samples.vcf.gz`: 500 unrelated
individuals (100 per super-population), sites polymorphic in these 500 only.

**Columns per variant:** `CHROM`, `POS`, `ID`, `REF`, `ALT`, `QUAL`, `FILTER`,
`INFO`, `FORMAT`, then one genotype column per individual (`0|0`, `0|1`, `1|1`;
`|` = phased).

**INFO fields** (recomputed for the 500; frequencies of the ALT allele):

| Field | Meaning | 1 | 2 | 3 | 4 |
|---|---|:-:|:-:|:-:|:-:|
| `AC`, `AN` | ALT allele count / total alleles (AN = 1,000 for 500 people) | ● | ● | ● | ○ |
| `AF` | ALT allele frequency across all 500 | ● | ● | ○ | ○ |
| `MAF` | Minor allele frequency = min(AF, 1 − AF) | **●** | ● | ○ | ○ |
| `AC_AFR` … `AC_SAS`, `AN_*` | Allele count / number per super-population (AN = 200 each) | | ○ | ● | |
| `AF_AFR` … `AF_SAS` | ALT frequency per super-population | | ○ | **●** | ○ |
| `MAF_AFR` … `MAF_SAS` | Minor allele frequency per super-population | ○ | | **●** | ○ |

Other INFO fields are inherited from the raw file and describe the variant
itself, not the samples: `SVTYPE`, `SVLEN`, `END`, `CHR2`, `END2`,
`ALGORITHMS`, `SOURCE`, `EVIDENCE` (structural variants) and `CM`. The full list
with descriptions is in `qc/500samples/vcf_info_fields.tsv`.

Raw-file tags computed on all 3,202 people (`*_unrel`, `AC_Het*`, `AC_Hom*`,
`HWE*`, `ExcHet*`) are **removed** during extraction, so every frequency in
the files describes our 500 individuals.

Variant type is not a single INFO field: select it with
`bcftools view -v snps` / `-v indels`. Multiallelic sites are already stored as
separate biallelic records, so one position can appear on two lines.

---

## 4. Other shared files

| File | Content | Used by |
|---|---|---|
| `metadata/selected_metadata_500samples.tsv` | `sample`, `pop` (26 populations), `super_pop` (5), `sex` | 3 (groups), all (sample counts) |
| `metadata/superpop_groups_500samples.tsv` | `sample` ↔ `super_pop`, the file used for `AF_*` | 3 |
| `data/annotations/genes_autosomes.bed` | All genes, BED6: chrom, start (0-based), end, gene_id, gene_name, strand | 1, 2, 3 (`bcftools view -R`) |
| `data/annotations/genes_autosomes_protein_coding.bed` | Same, protein-coding only | 1, 2, 3 |
| `data/reference/GRCh38_full_analysis_set_plus_decoy_hla.fa` | Reference genome sequence | 2 (composition, GC3, CpG) |
| `data/annotations/gencode.v50.annotation.gtf.gz` | Full gene models (all transcripts, exons, CDS) | 2 (CDS sequences, codons) |

---

## 5. Recommended common filters

So that results of the four mini-tasks are comparable (especially for
mini-task 4, which combines them), agree on one set, for example:

| Filter | Suggested value | Column |
|---|---|---|
| Gene type | `protein_coding` | `gene_type` |
| Has a family | `matched` | `mapping_status` |
| Minimum family size | ≥ 3 genes | `family_size` |
| Assembly quality | `n_fraction_gene` < 0.05 | `n_fraction_gene` |
| Variant type | biallelic SNVs (`-v snps -m2 -M2`) | VCF |
| Rare / common | MAF < 0.01 rare, ≥ 0.05 common | `MAF` |
| Normalisation | per kb of `gene_length`; per kb of `cds_length` for coding variants | |
