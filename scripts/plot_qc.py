#!/usr/bin/env python3
"""QC figures: variant counts/composition per chromosome, sample balance.

Outputs in $FIG_DIR:
  variants_by_chromosome.png, variant_composition.png,
  population_balance.png, population_composition.png
"""
import csv
import os
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch


def env(name):
    value = os.environ.get(name)
    if not value:
        sys.exit(f"ERROR: {name} not set - 'source scripts/config.sh' first")
    return value


QC_FILE = Path(env("QC_DIR")) / "genome_qc_summary.tsv"
META_FILE = Path(env("SAMPLE_META"))
FIG_DIR = Path(env("FIG_DIR"))
N_SAMPLES = int(env("N_SAMPLES"))
SUPERPOPS = env("SUPERPOPS").split()
FIG_DIR.mkdir(parents=True, exist_ok=True)

# --- Variant statistics ------------------------------------------------------
with QC_FILE.open(newline="") as f:
    data = list(csv.DictReader(f, delimiter="\t"))

chromosomes = [r["chromosome"] for r in data]
snps = np.array([int(r["snps"]) for r in data])
indels = np.array([int(r["indels"]) for r in data])
others = np.array([int(r["others"]) for r in data])
totals = np.array([int(r["total_records"]) for r in data])
x = np.arange(len(chromosomes))


def stacked(values, ylabel, title, filename, ylim=None):
    fig, ax = plt.subplots(figsize=(14, 6))
    bottom = np.zeros(len(x))
    for label, v in values:
        ax.bar(x, v, bottom=bottom, label=label)
        bottom += v
    ax.set_xticks(x)                                  # works on old matplotlib too
    ax.set_xticklabels(chromosomes, rotation=45)
    ax.set_ylabel(ylabel)
    if ylim:
        ax.set_ylim(*ylim)
    ax.set_title(title)
    ax.legend()
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    fig.savefig(FIG_DIR / filename, dpi=200)
    plt.close(fig)


stacked([("SNPs", snps / 1e6), ("Indels", indels / 1e6), ("Other", others / 1e6)],
        "Variant records (millions)",
        f"Variant records by chromosome — {N_SAMPLES} individuals",
        "variants_by_chromosome.png")
stacked([("SNPs", snps / totals * 100), ("Indels", indels / totals * 100),
         ("Other", others / totals * 100)],
        "Percentage of variant records (%)",
        f"Variant composition by chromosome — {N_SAMPLES} individuals",
        "variant_composition.png", ylim=(0, 100))

# --- Sample balance ----------------------------------------------------------
with META_FILE.open(newline="") as f:
    meta = list(csv.DictReader(f, delimiter="\t"))

if len(meta) != N_SAMPLES:
    raise ValueError(f"{META_FILE}: {len(meta)} samples, expected {N_SAMPLES}")
sp_counts = Counter(r["super_pop"] for r in meta)
if set(sp_counts) != set(SUPERPOPS):
    raise ValueError(f"Unexpected super-populations: {dict(sp_counts)}")

# Super-population totals, split by sex
fig, ax = plt.subplots(figsize=(8, 5))
female = [sum(1 for r in meta if r["super_pop"] == sp and r["sex"] == "female")
          for sp in SUPERPOPS]
male = [sp_counts[sp] - f for sp, f in zip(SUPERPOPS, female)]
ax.bar(SUPERPOPS, female, label="female")
ax.bar(SUPERPOPS, male, bottom=female, label="male")
for i, sp in enumerate(SUPERPOPS):
    ax.text(i, sp_counts[sp] * 1.01, str(sp_counts[sp]), ha="center", va="bottom")
ax.set_ylim(0, max(sp_counts.values()) * 1.12)
ax.set_ylabel("Selected individuals")
ax.set_title("Sample balance across 1000 Genomes super-populations")
ax.legend()
fig.tight_layout()
fig.savefig(FIG_DIR / "population_balance.png", dpi=200)
plt.close(fig)

# Populations within super-populations
pop_to_sp = {r["pop"]: r["super_pop"] for r in meta}
pop_counts = Counter(r["pop"] for r in meta)
pops = sorted(pop_counts, key=lambda p: (SUPERPOPS.index(pop_to_sp[p]), p))
colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
fig, ax = plt.subplots(figsize=(14, 5))
ax.bar(pops, [pop_counts[p] for p in pops],
       color=[colors[SUPERPOPS.index(pop_to_sp[p]) % len(colors)] for p in pops])
handles = [Patch(color=colors[i % len(colors)], label=sp)
           for i, sp in enumerate(SUPERPOPS)]
ax.set_ylabel("Selected individuals")
ax.set_title("Selected individuals per population")
ax.tick_params(axis="x", rotation=45)
ax.legend(handles=handles, ncol=5)                    # 'ncol' works on all versions
ax.grid(axis="y", alpha=0.2)
fig.tight_layout()
fig.savefig(FIG_DIR / "population_composition.png", dpi=200)
plt.close(fig)

print("=== QC visualization summary ===")
print(f"Chromosomes: {len(data)}")
print(f"Total variant records: {totals.sum():,}")
print(f"SNPs: {snps.sum():,} | Indels: {indels.sum():,} | Other: {others.sum():,}")
print(f"Selected samples: {len(meta)} | {dict(sp_counts)}")
print(f"Sex: {dict(Counter(r['sex'] for r in meta))}")
print(f"Plots saved in: {FIG_DIR}")
