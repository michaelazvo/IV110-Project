import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------------------
# Usage: python3 plot_final.py FAMILY_TABLE GENE_TABLE OUTPUT_DIR
# Final-presentation figures and tables (works with matplotlib >= 3.1):
#   5_pi_vs_tajima_d.png      every family: pi (log) vs mean Tajima's D,
#                             families with D > 0 and the 5 most / least diverse labelled
#   families_positive_d.tsv   families with mean Tajima's D > 0
#   top_families_genes.tsv    genes of the 10 most diverse families with their
#                             own pi and D: which genes drive a family's value
# ---------------------------------------------------------------------------
family_table, gene_table, outdir = sys.argv[1:4]
plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False})
NEUTRAL, HIGH, LOW, POS = "#5B6C8F", "#D1495B", "#2E86AB", "#E8A33D"


def num(x):
    return None if x in ("NA", "") else float(x)


fams = [r for r in csv.DictReader(open(family_table), delimiter="\t")
        if num(r["mean_tajima_d"]) is not None and float(r["pi"]) > 0]
fams.sort(key=lambda r: -float(r["pi"]))
pi = np.array([float(r["pi"]) * 1000 for r in fams])
d = np.array([float(r["mean_tajima_d"]) for r in fams])

# 5. pi vs Tajima's D ------------------------------------------------------------
top, bottom = fams[:5], fams[-5:]
positive = [r for r in fams if float(r["mean_tajima_d"]) > 0]
fig, ax = plt.subplots(figsize=(10, 6.5))
ax.scatter(pi, d, s=10, alpha=0.4, color=NEUTRAL, linewidths=0, label="all families")
top_ids = {r["family_id"] for r in top}
other_pos = [r for r in positive if r["family_id"] not in top_ids]
for group, color, label in [(other_pos, POS, "other families with D > 0"), (bottom, LOW, "5 least diverse"),
                            (top, HIGH, "5 most diverse")]:
    ax.scatter([float(r["pi"]) * 1000 for r in group], [float(r["mean_tajima_d"]) for r in group],
               s=45, color=color, edgecolors="black", linewidths=0.5, label=label, zorder=3)
SHORT = {"PTHR19944": "MHC class II (HLA)", "PTHR10462": "ABO family", "PTHR16736": "Cortexins",
         "PTHR23262": "Keratin-assoc. proteins", "PTHR10533": "Neuropeptide Y", "PTHR45787": "LMO1-4",
         "PTHR11579": "PCMT", "PTHR11668": "PP1 phosphatase", "PTHR11210": "RING box",
         "PTHR13936": "Profilin", "PTHR15416": "PKI", "PTHR14063": "LIN-7", "PTHR10129": "MAF"}
labelled = {r["family_id"]: r for r in top + positive}
# labels sit to the left of their points; going down from the highest one, each label
# is pushed down until it is at least `gap` below the previous one, so none overlap
gap = 0.15 * (d.max() - d.min()) / 2.5
last = None
for r in sorted(labelled.values(), key=lambda r: -float(r["mean_tajima_d"])):
    name = SHORT.get(r["family_id"], r["family_name"][:22].capitalize())
    x, y = float(r["pi"]) * 1000, float(r["mean_tajima_d"])
    ty = y if last is None else min(y, last - gap)
    last = ty
    ax.annotate(name, (x, y), xytext=(x / 2.4, ty), textcoords="data", ha="right", va="center",
                fontsize=11, fontweight="bold", color="0.15", zorder=5,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85),
                arrowprops=dict(arrowstyle="-", color="0.35", linewidth=0.8, shrinkA=0, shrinkB=4))
# the 5 least diverse: labels to the right of the points, stacked downwards
last = None
for r in sorted(bottom, key=lambda r: -float(r["mean_tajima_d"])):
    name = SHORT.get(r["family_id"], r["family_name"][:22].capitalize())
    x, y = float(r["pi"]) * 1000, float(r["mean_tajima_d"])
    ty = y + 0.25 if last is None else min(y + 0.25, last - gap)
    last = ty
    ax.annotate(name, (x, y), xytext=(0.03, ty), textcoords="data", ha="left", va="center",
                fontsize=11, fontweight="bold", color="0.15", zorder=5,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85),
                arrowprops=dict(arrowstyle="-", color="0.35", linewidth=0.8, shrinkA=0, shrinkB=4))
ax.axhline(0, color="black", linewidth=1)
ax.axhline(np.median(d), color="black", linewidth=1, linestyle="--")
ax.axvline(np.median(pi), color="black", linewidth=1, linestyle=":")
ax.set_xscale("log")
ax.set_xlabel("π per 1,000 bp of CDS (log scale)")
ax.set_ylabel("Mean Tajima's D of member genes")
ax.set_title("{} gene families: diversity vs Tajima's D".format(len(fams)))
ax.legend(loc="lower left", fontsize=11, framealpha=0.9)
fig.tight_layout()
fig.savefig("{}/5_pi_vs_tajima_d.png".format(outdir), dpi=200)
plt.close(fig)

# families with positive D ---------------------------------------------------------
with open("{}/families_positive_d.tsv".format(outdir), "w") as out:
    out.write("family_id\tfamily_name\tn_genes\tpi\tmean_tajima_d\tpi_rank\tgenes\n")
    rank = {r["family_id"]: i + 1 for i, r in enumerate(fams)}
    for r in sorted(positive, key=lambda r: -float(r["mean_tajima_d"])):
        out.write("\t".join([r["family_id"], r["family_name"], r["n_genes"], r["pi"],
                             r["mean_tajima_d"], str(rank[r["family_id"]]), r["genes"]]) + "\n")

# genes of the 10 most diverse families ---------------------------------------------
genes = {}
for g in csv.DictReader(open(gene_table), delimiter="\t"):
    genes.setdefault(g["family_id"], {})[g["gene_name"]] = g
with open("{}/top_families_genes.tsv".format(outdir), "w") as out:
    out.write("family_rank\tfamily_id\tfamily_name\tfamily_pi\tgene_name\tgene_pi\tgene_tajima_d\t"
              "accessible_bp\tn_snv\tshare_of_family_differences\n")
    for i, r in enumerate(fams[:10]):
        used = [genes.get(r["family_id"], {}).get(n) for n in r["genes"].split(",")]
        used = [g for g in used if g is not None]
        total = sum(float(g["pi"]) * int(g["accessible_bp"]) for g in used) or 1.0
        for g in sorted(used, key=lambda g: -float(g["pi"])):
            share = float(g["pi"]) * int(g["accessible_bp"]) / total
            out.write("\t".join(str(x) for x in [i + 1, r["family_id"], r["family_name"], r["pi"],
                      g["gene_name"], g["pi"], g["tajima_d"], g["accessible_bp"], g["n_snv"],
                      "{:.3f}".format(share)]) + "\n")
print("written to", outdir)
