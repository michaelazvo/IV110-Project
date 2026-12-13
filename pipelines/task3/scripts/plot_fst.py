#!/usr/bin/env python3
# plot_fst.py - bar chart of the top 15 families by Fst
# from an existing family_fst.tsv table (no pipeline rerun needed).
#
# Usage (in the directory with the table):
#   python3 plot_fst.py
# Output: fst_top15.png
#
# Families with fewer than 20 SNVs are skipped (Fst is unreliable
# for small samples). Immune-related families are highlighted in a
# different colour - see the README key results.
#
# Compatible with Python 3.7. No escape sequences.

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TAB = chr(9)
NL = chr(10)
N_TOP = 15
MIN_SNV = 20

SRC = "family_fst.tsv"
DST = "fst_top15.png"
BLUE = "#0279EE"
ORANGE = "#FF9400"
# immune-related PANTHER families among the Fst leaders
IMMUNE_IDS = {"PTHR46330"}   # TNF RECEPTOR SUPERFAMILY MEMBER 10B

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
            fst = float(f[col["fst"]])
        except ValueError:
            continue
        rows.append({"id": f[col["family_id"]],
                     "name": f[col["family_name"]] or f[col["family_id"]],
                     "n_snvs": n_snvs, "fst": fst})

ok = [r for r in rows if r["n_snvs"] >= MIN_SNV]
ok.sort(key=lambda r: r["fst"], reverse=True)
top = ok[:N_TOP]

names = [r["name"][:36] for r in top][::-1]
vals = [r["fst"] for r in top][::-1]
cols = [ORANGE if r["id"] in IMMUNE_IDS else BLUE for r in top][::-1]

fig, ax = plt.subplots(figsize=(8.5, 6.5))
bars = ax.barh(names, vals, color=cols)
ax.set_xlabel("Fst (differentiation across the five populations)",
              fontsize=12)
ax.set_title("Top %d gene families by Fst (families with >= %d SNVs)"
             % (len(top), MIN_SNV), fontsize=13)
ax.tick_params(axis="y", labelsize=9)
ax.set_xlim(0, max(vals) * 1.15)

for bar, r in zip(bars, [r for r in top][::-1]):
    ax.text(bar.get_width() + 0.004, bar.get_y() + bar.get_height() / 2,
            "%.2f" % r["fst"], va="center", fontsize=8)

fig.tight_layout()
fig.savefig(DST, dpi=200)
plt.close(fig)

print("Saved: " + DST + " (" + str(len(top)) + " families, n_snvs >= " +
      str(MIN_SNV) + ")")
for r in top:
    print("  " + r["id"] + " " + r["name"] + "  fst=" + "%.3f" % r["fst"] +
          "  snvs=" + str(r["n_snvs"]))
