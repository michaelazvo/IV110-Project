import csv
import sys

# ---------------------------------------------------------------------------
# Usage: python3 family_table_cds.py GENE_TABLE OUTPUT SUMMARY [MIN_GENES] [MIN_ACCESSIBLE] [DELETIONS]
# Combines the CDS gene table into PANTHER families.
# A gene is USED if: it has a PANTHER family, its CDS passes the codon checks
#   (cds_ok = 1) and >= MIN_ACCESSIBLE (default 0.5) of its CDS is accessible.
# A family is REPORTED if it has >= MIN_GENES (default 3) used genes.
#   pi, theta : pooled = all differences / all accessible CDS bases of the family
#   Tajima's D, GC, GC3, CpG o/e: mean of the member genes
# Families whose genes are all inaccessible are listed as "not measurable".
# DELETIONS (optional, genes_deletions.tsv from gene_deletions.py): genes are
#   excluded if >= 50 % of the gene lies in a common deletion (AF >= 1 %), or if
#   they have 0 SNVs despite >= 2,000 accessible CDS bases (~10+ SNVs expected).
# ---------------------------------------------------------------------------
gene_table, output, summary = sys.argv[1:4]
min_genes = int(sys.argv[4]) if len(sys.argv) > 4 else 3
min_frac = float(sys.argv[5]) if len(sys.argv) > 5 else 0.5
deletions_file = sys.argv[6] if len(sys.argv) > 6 else None
MIN_DEL_FRAC, ZERO_SNV_MIN_BP = 0.5, 2000

del_frac = {}
if deletions_file:
    with open(deletions_file) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            del_frac[r["gene_id"]] = float(r["del_frac"])

a1 = sum(1 / i for i in range(1, 1000))


def number(x):
    return None if x == "NA" else float(x)


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / len(values) if values else None


counts = {"genes": 0, "no_family": 0, "cds_check_failed": 0, "inaccessible": 0,
          "in_deletion": 0, "suspicious_zero": 0, "used": 0}
excluded_rows = []
families = {}
with open(gene_table) as f:
    for g in csv.DictReader(f, delimiter="\t"):
        counts["genes"] += 1
        if g["family_id"] == "NA":
            counts["no_family"] += 1
            continue
        fam = families.setdefault(g["family_id"], {"name": g["family_name"], "used": [], "inaccessible": []})
        if g["cds_ok"] != "1":
            counts["cds_check_failed"] += 1
        elif number(g["accessible_frac"]) < min_frac or g["pi"] == "NA":
            counts["inaccessible"] += 1
            fam["inaccessible"].append(g["gene_name"])
        elif del_frac.get(g["gene_id"], 0.0) >= MIN_DEL_FRAC:
            counts["in_deletion"] += 1
            excluded_rows.append((g["gene_id"], g["gene_name"], g["family_id"], "in_common_deletion"))
        elif deletions_file and g["n_snv"] == "0" and int(g["accessible_bp"]) >= ZERO_SNV_MIN_BP:
            counts["suspicious_zero"] += 1
            excluded_rows.append((g["gene_id"], g["gene_name"], g["family_id"], "zero_snv_long_cds"))
        else:
            counts["used"] += 1
            fam["used"].append(g)

rows, not_measurable, too_small = [], [], 0
for fid, fam in families.items():
    used = fam["used"]
    if not used and fam["inaccessible"]:
        not_measurable.append((fid, fam["name"], ",".join(fam["inaccessible"])))
    if len(used) < min_genes:
        too_small += 1
        continue
    acc = sum(int(g["accessible_bp"]) for g in used)
    snv = sum(int(g["n_snv"]) for g in used)
    diff = sum(number(g["pi"]) * int(g["accessible_bp"]) for g in used)
    rows.append({
        "family_id": fid, "family_name": fam["name"], "n_genes": len(used),
        "n_inaccessible": len(fam["inaccessible"]), "accessible_bp": acc, "n_snv": snv,
        "pi": diff / acc, "theta": snv / a1 / acc,
        "mean_tajima_d": mean(number(g["tajima_d"]) for g in used),
        "mean_gc": mean(number(g["gc"]) for g in used),
        "mean_gc3": mean(number(g["gc3"]) for g in used),
        "mean_cpg_oe": mean(number(g["cpg_oe"]) for g in used),
        "genes": ",".join(g["gene_name"] for g in used),
    })
rows.sort(key=lambda r: -r["pi"])


def fmt(x):
    if x is None:
        return "NA"
    if isinstance(x, float):
        return "{:.6g}".format(x)
    return str(x)


columns = list(rows[0].keys())
with open(output, "w") as out:
    out.write("\t".join(columns) + "\n")
    for r in rows:
        out.write("\t".join(fmt(r[c]) for c in columns) + "\n")

with open(output.replace(".tsv", "") + "_not_measurable.tsv", "w") as out:
    out.write("family_id\tfamily_name\tinaccessible_genes\n")
    for r in sorted(not_measurable):
        out.write("\t".join(r) + "\n")

with open(output.replace(".tsv", "") + "_excluded_genes.tsv", "w") as out:
    out.write("gene_id\tgene_name\tfamily_id\treason\n")
    for r in excluded_rows:
        out.write("\t".join(r) + "\n")

pis = sorted(r["pi"] for r in rows)
ds = sorted(r["mean_tajima_d"] for r in rows if r["mean_tajima_d"] is not None)
lines = [
    "=== CDS diversity per gene family ===",
    "protein-coding genes: {genes} | without PANTHER family: {no_family} | CDS check failed: {cds_check_failed}"
    " | < {f:.0%} accessible: {inaccessible} | in common deletion: {in_deletion}"
    " | 0 SNVs in long CDS: {suspicious_zero} | used: {used}".format(f=min_frac, **counts),
    "families with >= {} used genes: {} | smaller families skipped: {} | not measurable at all: {}".format(
        min_genes, len(rows), too_small, len(not_measurable)),
    "family pi  : median {:.3g}, range {:.3g} - {:.3g}".format(pis[len(pis) // 2], pis[0], pis[-1]),
    "family D   : median {:.3g}".format(ds[len(ds) // 2]) if ds else "family D: NA",
    "highest pi : " + "; ".join("{} ({}, n={}, {:.3g})".format(r["family_name"], r["family_id"], r["n_genes"], r["pi"]) for r in rows[:5]),
    "lowest pi  : " + "; ".join("{} ({}, n={}, {:.3g})".format(r["family_name"], r["family_id"], r["n_genes"], r["pi"]) for r in rows[-5:][::-1]),
]
open(summary, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
