#!/usr/bin/env python3
# plot_heatmap.py - redraws the heatmap from an existing family_pi.tsv
# table (no need to rerun the whole pipeline)
#
# Usage (in the directory with the table, e.g. in results/task3):
#   python3 plot_heatmap.py
# Output: pi_heatmap_top15.png  (top 15 families by pi_range, only families
# with at least 10 SNVs, larger fonts, pi values printed in the cells)
#
# Compatible with Python 3.7. No escape sequences.

import os
import sys
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TAB = chr(9)
NL = chr(10)
POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
N_TOP = 15
MIN_SNV = 10

SRC = "family_pi.tsv"
DST = "pi_heatmap_top15.png"

if not os.path.isfile(SRC):
    print("ERROR: " + SRC + " not found - run the script in the directory with the table")
    sys.exit(1)

rows = []
with open(SRC) as fh:
    header = fh.readline().rstrip(NL).split(TAB)
    col = {name: i for i, name in enumerate(header)}
    for line in fh:
        f = line.rstrip(NL).split(TAB)
        if len(f) < len(header):
            continue
        try:
            n_snvs = int(f[col["n_snvs"]])
            vals = [float(f[col["pi_" + p]]) for p in POPS]
            rng = float(f[col["pi_range"]])
        except ValueError:
            continue
        rows.append({
            "name": f[col["family_name"]] or f[col["family_id"]],
            "n_snvs": n_snvs,
            "vals": vals,
            "range": rng,
        })

rob = [r for r in rows if r["n_snvs"] >= MIN_SNV]
rob.sort(key=lambda r: r["range"], reverse=True)
top = rob[:N_TOP]

mat = np.array([r["vals"] for r in top])
zs = (mat - mat.mean(axis=1, keepdims=True)) / \
    (mat.std(axis=1, keepdims=True) + 1e-12)

labels = [r["name"][:34] for r in top]
fig, ax = plt.subplots(figsize=(7.5, 8.5))
im = ax.imshow(zs, aspect="auto", cmap="RdYlBu_r")

ax.set_xticks(range(len(POPS)))
ax.set_xticklabels(POPS, fontsize=12)
ax.set_yticks(range(len(top)))
ax.set_yticklabels(labels, fontsize=10)

# print the pi values directly into the cells (raw values, 2 decimals);
# text colour follows the displayed background (z-score colouring):
# white on dark cells, black on light
cmap = im.get_cmap()
norm = im.norm
for i in range(len(top)):
    for j in range(len(POPS)):
        val = mat[i, j]
        rgb = cmap(norm(zs[i, j]))[:3]
        luminance = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]
        txt_color = "white" if luminance < 0.5 else "black"
        ax.text(j, i, ("%.2f" % val), ha="center", va="center",
                fontsize=11, color=txt_color)

cbar = fig.colorbar(im, ax=ax, shrink=0.85)
cbar.set_label("pi z-score (per family)", fontsize=11)
ax.set_title("Most differentiated gene families (top %d by pi range)"
             % len(top), fontsize=13)
fig.tight_layout()
fig.savefig(DST, dpi=200)
plt.close(fig)

print("Saved: " + DST + " (" + str(len(top)) + " families)")
print("Families in the figure:")
for r in top:
    print("  " + r["name"] + "  range=" + ("%.3f" % r["range"]) +
          "  snvs=" + str(r["n_snvs"]))
