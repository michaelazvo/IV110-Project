import sys

# 1. Read the FASTA file: skip the header line (starts with ">"), join the rest
fasta = sys.argv[1]
seq = ""
for line in open(fasta):
    if not line.startswith(">"):
        seq += line.strip()
seq = seq.upper()                      # soft-masked repeats are lowercase -> unify

# 2. Count each base
a, c, g, t = seq.count("A"), seq.count("C"), seq.count("G"), seq.count("T")
n = len(seq) - (a + c + g + t)         # anything else, e.g. N = unknown base
acgt = a + c + g + t                   # only real bases are used below

# 3. GC content
gc = (g + c) / acgt

# 4. CpG observed / expected
cpg_observed = seq.count("CG")
cpg_expected = c * g / acgt
cpg_oe = cpg_observed / cpg_expected

print("length:", len(seq), " unknown (N):", n)
print("A C G T:", a, c, g, t)
print("GC content:", round(gc, 4))
print("CpG observed:", cpg_observed, " expected:", round(cpg_expected, 1),
      " o/e:", round(cpg_oe, 3))