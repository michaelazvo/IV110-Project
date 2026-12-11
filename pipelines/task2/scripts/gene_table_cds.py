import bisect
import csv
import gzip
import re
import subprocess
import sys

# ---------------------------------------------------------------------------
# Usage: python3 gene_table_cds.py CHROM ANNOTATION GTF VCF REFERENCE MASK OUTPUT
#
# One row per protein-coding gene on CHROM, computed on its CODING SEQUENCE (CDS)
# = coding exons of the canonical transcript (GENCODE), stop codon not included.
#   composition : GC, GC1/GC2/GC3 (codon positions, read on the gene's strand),
#                 CpG observed/expected; codon checks (length, ATG start, stop codons)
#   diversity   : biallelic SNVs at ACCESSIBLE CDS bases (1000 Genomes mask):
#                 S, pi, Watterson's theta, Tajima's D
# ---------------------------------------------------------------------------
chrom, annotation, gtf, vcf, ref, mask, output = sys.argv[1:8]

N_COPIES = 1000                                  # 500 people x 2 chromosome copies
n = N_COPIES
a1 = sum(1 / i for i in range(1, n))
a2 = sum(1 / i ** 2 for i in range(1, n))
b1 = (n + 1) / (3 * (n - 1))
b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
c1 = b1 - 1 / a1
c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)

STOPS = {"TAA", "TAG", "TGA"}
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def log(*args):
    print(chrom, *args, flush=True)


# 1. Genes: protein-coding on this chromosome, with their canonical transcript ----------
genes = {}
with open(annotation) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if (row["chromosome"] == chrom and row["gene_type"] == "protein_coding"
                and row["canonical_transcript_id"] != "NA"):
            genes[row["gene_id"]] = row
tx_to_gene = {g["canonical_transcript_id"]: gid for gid, g in genes.items()}
log("protein-coding genes:", len(genes))

# 2. Coding exons of those transcripts (GTF is 1-based, inclusive) -----------------
exons = {gid: [] for gid in genes}
re_tx = re.compile(r'transcript_id "([^"]+)"')
with gzip.open(gtf, "rt") as f:
    for line in f:
        if not line.startswith(chrom + "\t"):
            continue
        fields = line.split("\t", 8)
        if fields[2] != "CDS":
            continue
        m = re_tx.search(fields[8])
        if m and m.group(1) in tx_to_gene:
            exons[tx_to_gene[m.group(1)]].append((int(fields[3]), int(fields[4])))
for iv in exons.values():
    iv.sort()
log("genes with a canonical CDS:", sum(1 for v in exons.values() if v))

# 3. Chromosome sequence, read once ------------------------------------------------
fasta = subprocess.run(["samtools", "faidx", ref, chrom], stdout=subprocess.PIPE,
                       universal_newlines=True, check=True).stdout
seq = "".join(fasta.split("\n")[1:]).upper()
log("sequence length:", len(seq))

# 4. Accessible intervals (BED: 0-based, half-open) ----------------------------------
intervals = []
with open(mask) as f:
    for line in f:
        fields = line.split("\t")
        if fields[0] == chrom:
            intervals.append((int(fields[1]), int(fields[2])))
intervals.sort()
starts = [s for s, e in intervals]


def accessible_bases(start, end):
    """Accessible bases in start..end (1-based, inclusive)."""
    s0, e0 = start - 1, end
    i = max(bisect.bisect_right(starts, s0) - 1, 0)
    total = 0
    while i < len(intervals) and intervals[i][0] < e0:
        total += max(0, min(intervals[i][1], e0) - max(intervals[i][0], s0))
        i += 1
    return total


def is_accessible(pos):
    i = bisect.bisect_right(starts, pos - 1) - 1
    return i >= 0 and intervals[i][0] <= pos - 1 < intervals[i][1]


# 5. SNVs of the whole chromosome in ONE pass, assigned to coding exons -----------------
# every coding exon becomes (start, end, gene_id); a sweep over sorted positions
regions = sorted((s, e, gid) for gid, iv in exons.items() for s, e in iv)
stats = {gid: [0, 0.0, 0] for gid in genes}       # S, sum of pi, common SNVs
proc = subprocess.Popen(["bcftools", "query", "-i", 'TYPE="snp" && N_ALT=1',
                         "-f", "%POS\t%AC\t%AN\n", vcf],
                        stdout=subprocess.PIPE, universal_newlines=True)
i, active, n_read = 0, [], 0
for line in proc.stdout:
    pos, ac, an = map(int, line.split("\t"))
    n_read += 1
    if not active and (i >= len(regions) or pos < regions[i][0]):
        continue                                     # not in any coding exon
    while i < len(regions) and regions[i][0] <= pos:
        active.append(regions[i])
        i += 1
    active = [r for r in active if r[1] >= pos]
    if not active or not is_accessible(pos):
        continue
    p = ac / an
    pi_site = 2 * p * (1 - p) * an / (an - 1)
    for gid in {r[2] for r in active}:               # a gene counts each SNV once
        st = stats[gid]
        st[0] += 1
        st[1] += pi_site
        if 0.05 <= p <= 0.95:
            st[2] += 1
if proc.wait() != 0:
    sys.exit(chrom + ": bcftools query failed")
log("SNV records read:", n_read)


# 6. One row per gene -----------------------------------------------------------
def gc_fraction(s):
    acgt = sum(s.count(b) for b in "ACGT")
    return (s.count("G") + s.count("C")) / acgt if acgt else None


columns = ["gene_id", "gene_name", "family_id", "family_name", "strand",
           "cds_length", "cds_ok", "gc", "gc1", "gc2", "gc3", "cpg_oe",
           "accessible_bp", "accessible_frac", "n_snv", "n_common", "pi", "theta", "tajima_d"]


def fmt(x):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return "{:.6g}".format(x)
    return str(x)


with open(output, "w") as out:
    out.write("\t".join(columns) + "\n")
    for gid, g in genes.items():
        iv = exons[gid]
        if not iv:
            continue
        cds = "".join(seq[s - 1:e] for s, e in iv)        # plus strand, 5' -> 3' of the chromosome
        if g["strand"] == "-":
            cds = cds.translate(COMPLEMENT)[::-1]           # as the cell reads it
        L = len(cds)
        codons = [cds[k:k + 3] for k in range(0, L - L % 3, 3)]
        cds_ok = int(L % 3 == 0 and cds[:3] == "ATG"
                     and not any(c in STOPS for c in codons))   # GENCODE CDS excludes the stop codon
        a, c, gg, t = (cds.count(b) for b in "ACGT")
        acgt = a + c + gg + t
        cpg_oe = cds.count("CG") / (c * gg / acgt) if c and gg else None
        acc = sum(accessible_bases(s, e) for s, e in iv)
        S, sum_pi, common = stats[gid]
        pi = sum_pi / acc if acc else None
        theta = S / a1 / acc if acc else None
        d = (sum_pi - S / a1) / (e1 * S + e2 * S * (S - 1)) ** 0.5 if S > 0 else None
        values = [gid, g["gene_name"], g["family_id"], g["family_name"], g["strand"],
                  L, cds_ok, gc_fraction(cds),
                  gc_fraction("".join(x[0] for x in codons)),
                  gc_fraction("".join(x[1] for x in codons)),
                  gc_fraction("".join(x[2] for x in codons)),
                  cpg_oe, acc, acc / L, S, common, pi, theta, d]
        out.write("\t".join(fmt(v) for v in values) + "\n")

log("written:", output)
