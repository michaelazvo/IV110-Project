import csv
import sys

# ---------------------------------------------------------------------------
# Usage: python3 family_table.py GENE_TABLE OUTPUT [MIN_ACCESSIBLE_FRACTION]
# Combines the genes of gene_table.py into PANTHER families.
#   Genes used: with a PANTHER family and >= MIN_ACCESSIBLE_FRACTION accessible.
#   pi, theta : pooled = all differences / all accessible bases of the family
#   Tajima's D, GC, CpG o/e: mean of the member genes
# ---------------------------------------------------------------------------
gene_table, output = sys.argv[1:3]
min_frac = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5

N_COPIES = 1000
a1 = sum(1 / i for i in range(1, N_COPIES))


def number(x):
    return None if x == "NA" else float(x)


# 1. Read genes, sort them into families -------------------------------------------
families = {}          # family_id -> {"name": ..., "used": [genes], "excluded": [names]}
n_no_family = 0
with open(gene_table) as f:
    for g in csv.DictReader(f, delimiter="\t"):
        if g["family_id"] == "NA":
            n_no_family += 1
            continue
        fam = families.setdefault(g["family_id"],
                                  {"name": g["family_name"], "used": [], "excluded": []})
        if number(g["accessible_frac"]) >= min_frac and g["pi"] != "NA":
            fam["used"].append(g)
        else:
            fam["excluded"].append(g["gene_name"])


def mean(values):
    values = [v for v in values if v is not None]
    return sum(values) / len(values) if values else None


# 2. One row per family ----------------------------------------------------------
rows = []
for fid, fam in families.items():
    used = fam["used"]
    acc = sum(int(g["accessible_bp"]) for g in used)
    snv = sum(int(g["n_snv"]) for g in used)
    differences = sum(number(g["pi"]) * int(g["accessible_bp"]) for g in used)
    rows.append({
        "family_id": fid,
        "family_name": fam["name"],
        "n_genes": len(used),
        "n_excluded": len(fam["excluded"]),
        "accessible_bp": acc,
        "n_snv": snv,
        "pi": differences / acc if acc else None,
        "theta": snv / a1 / acc if acc else None,
        "mean_tajima_d": mean(number(g["tajima_d"]) for g in used),
        "mean_gc": mean(number(g["gc"]) for g in used),
        "mean_cpg_oe": mean(number(g["cpg_oe"]) for g in used),
        "genes": ",".join(g["gene_name"] for g in used),
        "excluded_genes": ",".join(fam["excluded"]),
    })

rows.sort(key=lambda r: (-r["n_genes"], r["family_id"]))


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

# 3. Summary ------------------------------------------------------------------
sizes = {}
for r in rows:
    sizes[r["n_genes"]] = sizes.get(r["n_genes"], 0) + 1
print("genes without a PANTHER family:", n_no_family)
print("families:", len(rows))
print("families by number of usable genes:",
      ", ".join("{} gene(s): {}".format(k, sizes[k]) for k in sorted(sizes)))
print("families with excluded (inaccessible) genes:", sum(1 for r in rows if r["n_excluded"]))
print("written:", output)
