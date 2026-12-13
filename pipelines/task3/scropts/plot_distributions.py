#!/usr/bin/env python3
# plot_distributions.py - regenerates only the pi distribution figure
# (pi_distributions.png) from an existing family_pi.tsv table.
# No need to rerun the pipeline - just the table in the same directory.
#
# Usage:
#   python3 plot_distributions.py
#
# Compatible with Python 3.7. No escape sequences.

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TAB = chr(9)
NL = chr(10)
POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
COLORS = {"AFR": "#0279EE", "AMR": "#FF9400", "EAS": "#75A025",
          "EUR": "#E9ED4C", "SAS": "#FD9BED"}

SRC = "family_pi.tsv"
DST = "pi_distributions.png"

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
            vals = [float(f[col["pi_" + p]]) for p in POPS]
        except (ValueError, KeyError):
            continue
        rows.append(vals)

fig, ax = plt.subplots(figsize=(8, 5))
for i, p in enumerate(POPS):
    vals = [r[i] for r in rows if r[i] > 0]
    if not vals:
        continue
    hist, edges = np.histogram(vals, bins=60, density=True)
    centers = (edges[:-1] + edges[1:]) / 2.0
    ax.plot(centers, hist, color=COLORS[p], label=p, linewidth=1.6)

ax.set_xlabel("pi per gene family (per kb of CDS)")
ax.set_ylabel("Density")
ax.set_title("Distribution of family diversity per population")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(DST, dpi=150)
plt.close(fig)

print("Saved: " + DST + " (" + str(len(rows)) + " families)")
