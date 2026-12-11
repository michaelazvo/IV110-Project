import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------------------
# Usage: python3 plot_cds.py FAMILY_TABLE OUTPUT_DIR
# Four figures from the CDS family table (works with matplotlib >= 3.1):
#   1_family_pi_distribution.png   how much diversity families carry
#   2_composition_vs_pi.png        GC3 and CpG o/e vs pi (Spearman rho)
#   3_extreme_families.png         15 highest and 15 lowest pi
#   4_tajima_d.png                 mean Tajima's D of families
# ---------------------------------------------------------------------------
family_table, outdir = sys.argv[1:3]
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
NEUTRAL, HIGH, LOW = "#5B6C8F", "#D1495B", "#2E86AB"

with open(family_table) as f:
    fams = list(csv.DictReader(f, delimiter="\t"))
pi = np.array([float(r["pi"]) for r in fams])
n_fam = len(fams)


def save(fig, name):
    fig.tight_layout()
    fig.savefig("{}/{}".format(outdir, name), dpi=200)
    plt.close(fig)


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return np.corrcoef(rx, ry)[0, 1]


# 1. distribution of family pi --------------------------------------------------
pos = pi[pi > 0]
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.hist(np.log10(pos), bins=40, color=NEUTRAL)
med = np.median(pi)
ax.axvline(np.log10(med), color="black", linewidth=1, linestyle="--")
ax.text(np.log10(med), ax.get_ylim()[1] * 0.95, "  median {:.2e}".format(med), va="top")
ax.set_xlabel("log10 nucleotide diversity π per site (CDS)")
ax.set_ylabel("Gene families")
title = "Diversity of {} gene families (≥ 3 genes)".format(n_fam)
if (pi == 0).sum():
    title += "; {} with π = 0 not shown".format(int((pi == 0).sum()))
ax.set_title(title)
save(fig, "1_family_pi_distribution.png")

# 2. composition vs diversity ----------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, col, label in [(axes[0], "mean_gc3", "Mean GC3 (3rd codon position)"),
                       (axes[1], "mean_cpg_oe", "Mean CpG observed/expected")]:
    pts = [(float(r[col]), float(r["pi"])) for r in fams if r[col] != "NA" and float(r["pi"]) > 0]
    x, y = np.array(pts).T
    ax.scatter(x, y, s=10, alpha=0.5, color=NEUTRAL, linewidths=0)
    ax.set_yscale("log")
    ax.set_xlabel(label)
    ax.set_ylabel("π per site (CDS)")
    ax.set_title("Spearman ρ = {:+.2f} (n = {})".format(spearman(x, y), len(x)))
fig.suptitle("Does sequence composition explain diversity?")
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig("{}/2_composition_vs_pi.png".format(outdir), dpi=200)
plt.close(fig)

# 3. highest and lowest pi -----------------------------------------------------
order = sorted(fams, key=lambda r: float(r["pi"]))
k = min(15, len(order) // 2)                       # 15 each, fewer if there are few families
low, high = order[:k], order[-k:]
rows = low + high                                   # ascending: lowest at the bottom, highest on top
fig, ax = plt.subplots(figsize=(10, 9))
y = np.arange(len(rows))
ax.barh(y, [float(r["pi"]) * 1000 for r in rows],
        color=[HIGH if r in high else LOW for r in rows])
ax.set_yticks(y)
ax.set_yticklabels(["{} ({}, n={})".format(r["family_name"][:34], r["family_id"], r["n_genes"]) for r in rows],
                   fontsize=8)
ax.axvline(med * 1000, color="black", linewidth=1, linestyle="--")
ax.set_xlabel("π per 1,000 bp (CDS); dashed line = median of all families")
ax.set_title("{} most and {} least diverse gene families".format(k, k))
save(fig, "3_extreme_families.png")

# 4. Tajima's D ------------------------------------------------------------------
d = np.array([float(r["mean_tajima_d"]) for r in fams if r["mean_tajima_d"] != "NA"])
fig, ax = plt.subplots(figsize=(8, 4.5))
ax.hist(d, bins=40, color=NEUTRAL)
ax.axvline(0, color="black", linewidth=1)
ax.axvline(np.median(d), color="black", linewidth=1, linestyle="--")
ax.text(np.median(d), ax.get_ylim()[1] * 0.95, "  median {:.2f}".format(np.median(d)), va="top")
ax.set_xlabel("Mean Tajima's D of member genes (CDS)")
ax.set_ylabel("Gene families")
ax.set_title("D < 0: excess of rare variants (population growth, purifying selection)", fontsize=10)
save(fig, "4_tajima_d.png")

print("figures written to", outdir)
