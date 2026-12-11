#!/usr/bin/env python3
"""
Extend the autosomal annotation table with everything the four mini-tasks need.

Input : data/annotations/master_annotation_table_autosomes.tsv  (chr1-22)
        GENCODE v50 GTF, HGNC complete set, GRCh38 FASTA, UCSC cytobands
Output: master_annotation_table_extended.tsv   one row per gene, new columns:
          gene_length                 gene span in bp (end - start + 1)
          canonical_transcript_id     Ensembl canonical transcript
          exon_count                  exons of the canonical transcript
          transcript_length           exonic length of the canonical transcript
          cds_length                  coding length of the canonical transcript (0 = non-coding)
          gc_gene                     GC fraction of the gene span (A/C/G/T only)
          gc_cds                      GC fraction of the canonical CDS (NA if none)
          n_fraction_gene             fraction of N (unresolved) bases in the gene span
          hgnc_gene_group             HGNC gene group(s), '|'-separated
          family_size                 genes of the same PANTHER family in this table
          cytoband                    e.g. 17p13.1 (band of the gene midpoint)
          arm                         p / q
          distance_to_centromere      bp (0 = overlaps the centromere)
          distance_to_telomere        bp to the nearer chromosome end
          relative_position           gene midpoint / chromosome length (0-1)
        genes_autosomes.bed, genes_autosomes_protein_coding.bed  (0-based BED6)
        gene_families_summary.tsv   one row per PANTHER family

Standard library only. Run through annotation_phase1b.pbs (needs ~6 GB RAM).
"""
import csv
import gzip
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path


def env(name):
    value = os.environ.get(name)
    if not value:
        sys.exit(f"ERROR: {name} not set - 'source scripts/config_annotation.sh' first")
    return value


IN_TABLE = Path(env("ANNOT_AUTOSOMES"))
GTF = Path(env("GENCODE_GTF"))
HGNC = Path(env("HGNC_FILE"))
FASTA = Path(env("REF_FASTA"))
CYTOBAND = Path(env("CYTOBAND"))
OUT_TABLE = Path(env("ANNOT_EXTENDED"))
OUT_BED = Path(env("GENES_BED"))
OUT_BED_PC = Path(env("GENES_BED_PC"))
OUT_FAMILIES = Path(env("FAMILY_TABLE"))
REPORT = Path(env("ANNOT_REPORT"))

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def log(msg):
    print(msg, flush=True)


# 1. Genes --------------------------------------------------------------------
with IN_TABLE.open(newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")
    in_columns = reader.fieldnames
    genes = list(reader)
for g in genes:
    g["start"], g["end"] = int(g["start"]), int(g["end"])
    if g["chromosome"] not in AUTOSOMES:
        sys.exit(f"ERROR: {g['gene_id']} is on {g['chromosome']} - use the autosome table")
by_id = {g["gene_id"]: g for g in genes}
log(f"Genes: {len(genes):,}")

# 2. Canonical transcripts, exons and CDS from GENCODE -------------------------
re_gene = re.compile(r'gene_id "([^"]+)"')
re_tx = re.compile(r'transcript_id "([^"]+)"')
canonical = {}                      # transcript_id -> gene_id
exons = defaultdict(list)           # gene_id -> [(start, end)]
cds = defaultdict(list)             # gene_id -> [(start, end)]

with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        fields = line.split("\t", 8)
        feature = fields[2]
        if feature not in ("transcript", "exon", "CDS"):
            continue
        attrs = fields[8]
        tx = re_tx.search(attrs).group(1)
        if feature == "transcript":
            if 'tag "Ensembl_canonical"' in attrs:
                gid = re_gene.search(attrs).group(1)
                if gid in by_id:
                    canonical[tx] = gid
        elif tx in canonical:
            target = exons if feature == "exon" else cds
            target[canonical[tx]].append((int(fields[3]), int(fields[4])))

tx_of_gene = {gid: tx for tx, gid in canonical.items()}
log(f"Canonical transcripts: {len(tx_of_gene):,}")

# 3. HGNC gene groups ---------------------------------------------------------
hgnc_groups = {}
with HGNC.open(newline="") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        group = (row.get("gene_group") or "").strip().strip('"')
        if group:
            hgnc_groups[row["hgnc_id"].strip()] = group

# 4. Cytobands + centromeres ----------------------------------------------------
bands = defaultdict(list)           # chrom -> [(start0, end, name)]
centromere = {}                     # chrom -> (start0, end)
with gzip.open(CYTOBAND, "rt") as f:
    for line in f:
        chrom, s, e, name, stain = line.rstrip("\n").split("\t")
        if chrom not in AUTOSOMES:
            continue
        s, e = int(s), int(e)
        bands[chrom].append((s, e, name))
        if stain == "acen":
            cs, ce = centromere.get(chrom, (s, e))
            centromere[chrom] = (min(cs, s), max(ce, e))
missing_cen = sorted({g["chromosome"] for g in genes} - set(centromere))
if missing_cen:
    sys.exit(f"ERROR: no centromere in cytobands for {missing_cen}")


def band_at(chrom, pos):
    for s, e, name in bands[chrom]:
        if s < pos <= e:
            return name
    return "NA"


# 5. Sequence-based metrics, one chromosome at a time -------------------------
genes_by_chrom = defaultdict(list)
for g in genes:
    genes_by_chrom[g["chromosome"]].append(g)
chrom_len = {}


def gc_of(seq, intervals):
    """GC fraction and N fraction over 1-based inclusive intervals."""
    gc = at = n = 0
    for s, e in intervals:
        s0 = s - 1
        g_ = seq.count(b"G", s0, e)
        c_ = seq.count(b"C", s0, e)
        a_ = seq.count(b"A", s0, e)
        t_ = seq.count(b"T", s0, e)
        gc += g_ + c_
        at += a_ + t_
        n += (e - s0) - (g_ + c_ + a_ + t_)
    acgt = gc + at
    total = acgt + n
    return (gc / acgt if acgt else None), (n / total if total else None)


def process_chrom(chrom, seq):
    chrom_len[chrom] = len(seq)
    cen_s, cen_e = centromere[chrom]
    for g in genes_by_chrom[chrom]:
        s, e = g["start"], g["end"]
        if e > len(seq):
            sys.exit(f"ERROR: {g['gene_id']} ends at {e} beyond {chrom} length {len(seq)}")
        gc, nfrac = gc_of(seq, [(s, e)])
        g["gc_gene"] = gc
        g["n_fraction_gene"] = nfrac
        g["gc_cds"] = gc_of(seq, cds[g["gene_id"]])[0] if cds[g["gene_id"]] else None

        mid = (s + e) // 2
        band = band_at(chrom, mid)
        g["cytoband"] = chrom[3:] + band if band != "NA" else "NA"
        g["arm"] = band[0] if band != "NA" and band[0] in "pq" else "NA"
        if e < cen_s:
            g["distance_to_centromere"] = cen_s - e
        elif s > cen_e:
            g["distance_to_centromere"] = s - cen_e
        else:
            g["distance_to_centromere"] = 0
        g["distance_to_telomere"] = min(s - 1, len(seq) - e)
        g["relative_position"] = mid / len(seq)


wanted = set(genes_by_chrom)
current, seq = None, None
with FASTA.open("rb") as f:
    for line in f:
        if line.startswith(b">"):
            if current:
                process_chrom(current, seq.upper())
                log(f"  {current}: {len(seq):,} bp, {len(genes_by_chrom[current]):,} genes")
            name = line[1:].split()[0].decode()
            current = name if name in wanted else None
            seq = bytearray() if current else None
        elif current:
            seq.extend(line.rstrip())
    if current:
        process_chrom(current, seq.upper())
        log(f"  {current}: {len(seq):,} bp, {len(genes_by_chrom[current]):,} genes")
seq = None

missing_chroms = sorted(wanted - set(chrom_len))
if missing_chroms:
    sys.exit(f"ERROR: chromosomes not found in FASTA: {missing_chroms}")

# 6. Remaining columns ----------------------------------------------------------
family_counts = Counter(g["family_id"] for g in genes if g["family_id"] != "NA")

for g in genes:
    gid = g["gene_id"]
    g["gene_length"] = g["end"] - g["start"] + 1
    g["canonical_transcript_id"] = tx_of_gene.get(gid, "NA")
    g["exon_count"] = len(exons[gid])
    g["transcript_length"] = sum(e - s + 1 for s, e in exons[gid])
    g["cds_length"] = sum(e - s + 1 for s, e in cds[gid])
    groups = []
    for h in g["hgnc_id"].split(";"):
        if h in hgnc_groups:
            groups.extend(x for x in hgnc_groups[h].split("|") if x not in groups)
    g["hgnc_gene_group"] = "|".join(groups) if groups else "NA"
    g["family_size"] = family_counts.get(g["family_id"], "NA")

new_columns = [
    "gene_length", "canonical_transcript_id", "exon_count", "transcript_length",
    "cds_length", "gc_gene", "gc_cds", "n_fraction_gene", "hgnc_gene_group",
    "family_size", "cytoband", "arm", "distance_to_centromere",
    "distance_to_telomere", "relative_position",
]


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return f"{v:.4f}"
    return v


chrom_order = {c: i for i, c in enumerate(AUTOSOMES)}
genes.sort(key=lambda g: (chrom_order[g["chromosome"]], g["start"], g["end"], g["gene_id"]))

with OUT_TABLE.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=in_columns + new_columns,
                            delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    for g in genes:
        writer.writerow({k: fmt(g[k]) for k in in_columns + new_columns})

# 7. BED files (0-based, half-open) ------------------------------------------
for path, keep in ((OUT_BED, lambda g: True),
                   (OUT_BED_PC, lambda g: g["gene_type"] == "protein_coding")):
    with path.open("w") as f:
        for g in genes:
            if keep(g):
                f.write(f"{g['chromosome']}\t{g['start'] - 1}\t{g['end']}\t"
                        f"{g['gene_id']}\t{g['gene_name']}\t{g['strand']}\n")

# 8. Family summary -------------------------------------------------------------
fams = defaultdict(list)
for g in genes:
    if g["family_id"] != "NA":
        fams[g["family_id"]].append(g)

with OUT_FAMILIES.open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["family_id", "family_name", "n_genes", "n_chromosomes", "chromosomes",
                "total_gene_length", "total_cds_length", "mean_gc_cds", "genes"])
    for fid, members in sorted(fams.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        chroms = sorted({m["chromosome"] for m in members}, key=chrom_order.get)
        gcs = [m["gc_cds"] for m in members if m["gc_cds"] is not None]
        names = Counter(m["family_name"] for m in members if m["family_name"] != "NA")
        w.writerow([
            fid, names.most_common(1)[0][0] if names else "NA", len(members),
            len(chroms), ",".join(chroms),
            sum(m["gene_length"] for m in members),
            sum(m["cds_length"] for m in members),
            f"{sum(gcs) / len(gcs):.4f}" if gcs else "NA",
            ",".join(sorted(m["gene_name"] for m in members)),
        ])

# 9. Report + sanity checks -----------------------------------------------------
pc = [g for g in genes if g["gene_type"] == "protein_coding"]
errors = []
if any(g["gc_gene"] is not None and not 0 <= g["gc_gene"] <= 1 for g in genes):
    errors.append("GC fraction outside 0-1")
pc_no_cds = [g["gene_name"] for g in pc if g["cds_length"] == 0]
if len(pc_no_cds) > 0.02 * len(pc):
    errors.append(f"{len(pc_no_cds)} protein-coding genes without canonical CDS (>2%)")
gc_pc = [g["gc_cds"] for g in pc if g["gc_cds"] is not None]

lines = [
    "=== Extended annotation (chr1-22) ===",
    f"Genes: {len(genes):,} | protein-coding: {len(pc):,}",
    f"With canonical transcript: {sum(1 for g in genes if g['canonical_transcript_id'] != 'NA'):,}",
    f"Protein-coding without canonical CDS: {len(pc_no_cds)} {pc_no_cds[:10]}",
    f"Mean CDS GC (protein-coding): {sum(gc_pc) / len(gc_pc):.4f}" if gc_pc else "Mean CDS GC: NA",
    f"Genes with HGNC gene group: {sum(1 for g in genes if g['hgnc_gene_group'] != 'NA'):,}",
    f"PANTHER families: {len(fams):,} | singletons: "
    f"{sum(1 for m in fams.values() if len(m) == 1):,} | largest: "
    f"{max(len(m) for m in fams.values()) if fams else 0}",
    f"Outputs: {OUT_TABLE.name}, {OUT_BED.name}, {OUT_BED_PC.name}, {OUT_FAMILIES.name}",
    f"Errors: {len(errors)}",
    *errors,
]
REPORT.parent.mkdir(parents=True, exist_ok=True)
REPORT.write_text("\n".join(lines) + "\n")
log("\n".join(lines))
if errors:
    sys.exit("Extended annotation failed checks")
