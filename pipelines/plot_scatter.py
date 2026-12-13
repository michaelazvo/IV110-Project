#!/usr/bin/env python3
# plot_scatter.py - redraws the scatter plot from an existing
# family_pi.tsv table (no need to rerun the whole pipeline).
# Readable labels of the top families.
#
# Usage (in the directory with the table):
#   python3 plot_scatter.py
# Output: pi_scatter_clean.png
#
# Compatible with Python 3.7. No escape sequences.

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TAB = chr(9)
NL = chr(10)
POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
N_LABEL = 4
MIN_SNV = 10
MIN_VAL = 0.05   # label only families visible in the plot

SRC = "family_pi.tsv"
DST = "pi_scatter_clean.png"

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
            vals = {p: float(f[col["pi_" + p]]) for p in POPS}
            rng = float(f[col["pi_range"]])
            n_snvs = int(f[col["n_snvs"]])
        except ValueError:
            continue
        rows.append({"name": f[col["family_name"]] or f[col["family_id"]],
                     "vals": vals, "range": rng, "n_snvs": n_snvs})

# the most contrasted pair of populations (by the ratio of medians)
import numpy as np
med = {p: float(np.median([r["vals"][p] for r in rows if r["vals"][p] > 0]))
       for p in POPS}
pair = max(((a, b) for i, a in enumerate(POPS) for b in POPS[i + 1:]),
           key=lambda ab: max(med[ab[0]], med[ab[1]]) /
           max(min(med[ab[0]], med[ab[1]]), 1e-12))

x_all = [r["vals"][pair[0]] for r in rows]
y_all = [r["vals"][pair[1]] for r in rows]

fig, ax = plt.subplots(figsize=(7.5, 7.5))
ax.scatter(x_all, y_all, s=10, alpha=0.35, color="#0279EE",
           edgecolors="none")
m = max(max(x_all), max(y_all)) or 1.0
ax.plot([0, m], [0, m], color="grey", linewidth=0.8, linestyle="--")

# labels: top families by pi_range (enough SNVs and visible in the plot)
# + the family with the highest mean pi (typically MHC - top right corner)
cand = [r for r in rows
        if r["n_snvs"] >= MIN_SNV and r["range"] > 0
        and max(r["vals"][pair[0]], r["vals"][pair[1]]) >= MIN_VAL]
cand.sort(key=lambda r: r["range"], reverse=True)
labeled = cand[:N_LABEL]
top_mean = max(rows, key=lambda r: sum(r["vals"].values()))
if top_mean not in labeled:
    labeled.append(top_mean)

offsets = [(12, 8), (12, -10), (-14, 10), (14, -16), (16, 2)]
for k, r in enumerate(labeled):
    x = r["vals"][pair[0]]
    y = r["vals"][pair[1]]
    dx, dy = offsets[k % len(offsets)]
    ax.annotate(r["name"][:30],
                xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                fontsize=8.5, color="black",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none",
                          alpha=0.7),
                arrowprops=dict(arrowstyle="-", color="grey",
                                linewidth=0.6, shrinkB=2))

ax.set_xlabel("pi per family, " + pair[0], fontsize=12)
ax.set_ylabel("pi per family, " + pair[1], fontsize=12)
ax.set_title("Family diversity: " + pair[0] + " vs " + pair[1],
             fontsize=13)
ax.set_xlim(-0.15, m * 1.05)
ax.set_ylim(-0.15, m * 1.05)
fig.tight_layout()
fig.savefig(DST, dpi=200)
plt.close(fig)

print("Saved: " + DST)
print("Labeled families (top " + str(N_LABEL) + " by pi_range):")
for r in cand[:N_LABEL]:
    print("  " + r["name"])
print("Population pair: " + pair[0] + " vs " + pair[1])
