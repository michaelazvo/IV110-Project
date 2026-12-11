import bisect
import csv
import subprocess
import sys

# ---------------------------------------------------------------------------
# Usage: python3 gene_table.py CHROM ANNOTATION VCF REFERENCE MASK OUTPUT [GENE]
# For every protein-coding gene on CHROM:
#   composition over the whole gene (GC, CpG o/e)
#   diversity over ACCESSIBLE bases only (MASK = BED of bases that pass the
#   1000 Genomes accessibility mask): S, pi, theta, Tajima's D
# Optional GENE = only that gene (for testing).
# ---------------------------------------------------------------------------
chrom, annotation, vcf, ref, mask, output = sys.argv[1:7]
only_gene = sys.argv[7] if len(sys.argv) > 7 else None

N_COPIES = 1000                                  # 500 people x 2 chromosome copies

# Constants for theta and Tajima's D (they depend only on the number of copies)
n = N_COPIES
a1 = sum(1 / i for i in range(1, n))             # 1 + 1/2 + ... + 1/999
a2 = sum(1 / i ** 2 for i in range(1, n))
b1 = (n + 1) / (3 * (n - 1))
b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
c1 = b1 - 1 / a1
c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
e1 = c1 / a1
e2 = c2 / (a1 ** 2 + a2)

# 0. Accessible intervals of this chromosome --------------------------------------
# BED is 0-based, half-open: "chr22 100 200" = bases 101..200 in 1-based counting.
# Accept both "chr22" and "22" as chromosome names in the mask.
names = {chrom, chrom.replace("chr", "")}
intervals = []
with open(mask) as f:
    for line in f:
        fields = line.split("\t")
        if fields[0] in names:
            intervals.append((int(fields[1]), int(fields[2])))
intervals.sort()
starts = [s for s, e in intervals]
print(chrom, "accessible intervals:", len(intervals),
      " bases:", sum(e - s for s, e in intervals))
if not intervals:
    sys.exit("ERROR: no mask intervals for " + chrom + " - check the chromosome names in the mask")


def accessible_bases(start, end):
    """Number of accessible bases in start..end (1-based, inclusive)."""
    s0, e0 = start - 1, end                      # the same range as BED (0-based, half-open)
    i = max(bisect.bisect_right(starts, s0) - 1, 0)
    total = 0
    while i < len(intervals) and intervals[i][0] < e0:
        s, e = intervals[i]
        total += max(0, min(e, e0) - max(s, s0))
        i += 1
    return total


def is_accessible(pos):
    """Is the 1-based position pos inside an accessible interval?"""
    i = bisect.bisect_right(starts, pos - 1) - 1
    return i >= 0 and intervals[i][0] <= pos - 1 < intervals[i][1]


def run(command):
    """Run a shell command and return what it prints."""
    result = subprocess.run(command, stdout=subprocess.PIPE, universal_newlines=True, check=True)
    return result.stdout


def composition(region):
    """GC content and CpG o/e of the whole gene - the same as composition_one.py."""
    fasta = run(["samtools", "faidx", ref, region])
    seq = "".join(line for line in fasta.splitlines() if not line.startswith(">")).upper()
    a, c, g, t = seq.count("A"), seq.count("C"), seq.count("G"), seq.count("T")
    acgt = a + c + g + t
    gc = (g + c) / acgt if acgt else None
    cpg_oe = seq.count("CG") / (c * g / acgt) if c and g else None
    return acgt, len(seq) - acgt, gc, cpg_oe


def diversity(region, acc_length):
    """S, pi, theta and Tajima's D from biallelic SNVs at accessible positions."""
    out = run(["bcftools", "query", "-r", region,
               "-i", 'TYPE="snp" && N_ALT=1', "-f", "%POS\t%AC\t%AN\n", vcf])
    S_all, S, sum_pi, common = 0, 0, 0.0, 0
    for line in out.splitlines():
        pos, ac, an = map(int, line.split("\t"))
        S_all += 1
        if not is_accessible(pos):
            continue                             # SNV in a masked base: ignore it
        p = ac / an
        sum_pi += 2 * p * (1 - p) * an / (an - 1)
        S += 1
        if 0.05 <= p <= 0.95:
            common += 1
    if acc_length == 0:
        return S_all, S, common, None, None, None
    pi = sum_pi / acc_length
    theta = S / a1 / acc_length
    tajima_d = (sum_pi - S / a1) / (e1 * S + e2 * S * (S - 1)) ** 0.5 if S > 0 else None
    return S_all, S, common, pi, theta, tajima_d


# 1. Genes to process ---------------------------------------------------------
genes = []
with open(annotation) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["chromosome"] != chrom or row["gene_type"] != "protein_coding":
            continue
        if only_gene and row["gene_name"] != only_gene:
            continue
        genes.append(row)
print(chrom, "protein-coding genes:", len(genes))

# 2. One row per gene -----------------------------------------------------------
columns = ["gene_id", "gene_name", "family_id", "family_name", "start", "end",
           "length", "n_unknown", "gc", "cpg_oe",
           "accessible_bp", "accessible_frac",
           "n_snv_all", "n_snv", "n_common", "pi", "theta", "tajima_d"]


def fmt(x):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return "{:.6g}".format(x)
    return str(x)


with open(output, "w") as out:
    out.write("\t".join(columns) + "\n")
    for i, g in enumerate(genes, start=1):
        start, end = int(g["start"]), int(g["end"])
        region = "{}:{}-{}".format(chrom, start, end)
        length, n_unknown, gc, cpg_oe = composition(region)
        acc = accessible_bases(start, end)
        S_all, S, common, pi, theta, tajima_d = diversity(region, acc)
        values = [g["gene_id"], g["gene_name"], g["family_id"], g["family_name"],
                  start, end, length, n_unknown, gc, cpg_oe,
                  acc, acc / (end - start + 1),
                  S_all, S, common, pi, theta, tajima_d]
        out.write("\t".join(fmt(v) for v in values) + "\n")
        if i % 50 == 0:
            print("  done:", i)

print("written:", output)
