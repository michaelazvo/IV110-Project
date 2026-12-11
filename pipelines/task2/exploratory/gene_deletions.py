import bisect
import csv
import sys

# ---------------------------------------------------------------------------
# Usage: python3 gene_deletions.py GENE_TABLE DELETIONS_BED OUTPUT
# For every gene of gene_table.py: how much of it lies inside common deletions.
#   DELETIONS_BED: chromosome, start (0-based), end, AF  - one line per deletion
#   del_frac   : share of the gene covered by at least one deletion
#   del_max_af : AF of the most common deletion overlapping the gene (0 = none)
#   n_del      : number of deletions overlapping the gene
# The annotation table is needed for the chromosome of each gene.
# ---------------------------------------------------------------------------
gene_table, deletions_bed, output = sys.argv[1:4]

# 1. Deletions per chromosome ------------------------------------------------------
dels = {}                                        # chrom -> [(start0, end, af)]
with open(deletions_bed) as f:
    for line in f:
        chrom, s, e, af = line.split()[:4]
        dels.setdefault(chrom, []).append((int(s), int(e), float(af)))


def merge(intervals):
    """Join overlapping intervals so that no base is counted twice."""
    merged = []
    for s, e in sorted(intervals):
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return merged


merged = {c: merge([(s, e) for s, e, af in v]) for c, v in dels.items()}
merged_starts = {c: [s for s, e in v] for c, v in merged.items()}
for v in dels.values():
    v.sort()
del_starts = {c: [s for s, e, af in v] for c, v in dels.items()}
longest = {c: max(e - s for s, e, af in v) for c, v in dels.items()}


def covered(chrom, s0, e0):
    """Bases of [s0, e0) inside merged deletions."""
    iv, st = merged.get(chrom, []), merged_starts.get(chrom, [])
    i = max(bisect.bisect_right(st, s0) - 1, 0)
    total = 0
    while i < len(iv) and iv[i][0] < e0:
        total += max(0, min(iv[i][1], e0) - max(iv[i][0], s0))
        i += 1
    return total


def overlapping(chrom, s0, e0):
    """All deletions overlapping [s0, e0)."""
    iv, st = dels.get(chrom, []), del_starts.get(chrom, [])
    # a deletion starting up to 'longest' bases before s0 can still reach into the gene
    i = bisect.bisect_left(st, s0 - longest.get(chrom, 0))
    hits = []
    while i < len(iv) and iv[i][0] < e0:
        if iv[i][1] > s0:
            hits.append(iv[i])
        i += 1
    return hits


# 2. Genes ---------------------------------------------------------------------
chrom_of = {}
with open("data/annotations/master_annotation_table_extended.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        chrom_of[row["gene_id"]] = row["chromosome"]

with open(gene_table) as f, open(output, "w") as out:
    out.write("gene_id\tgene_name\tdel_frac\tdel_max_af\tn_del\n")
    for g in csv.DictReader(f, delimiter="\t"):
        chrom = chrom_of[g["gene_id"]]
        s0, e0 = int(g["start"]) - 1, int(g["end"])
        hits = overlapping(chrom, s0, e0)
        frac = covered(chrom, s0, e0) / (e0 - s0)
        max_af = max((af for s, e, af in hits), default=0.0)
        out.write("{}\t{}\t{:.4f}\t{:.4f}\t{}\n".format(
            g["gene_id"], g["gene_name"], frac, max_af, len(hits)))

print("written:", output)
