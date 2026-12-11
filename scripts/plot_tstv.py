#!/usr/bin/env python3
"""Ts/Tv ratio per chromosome + genome-wide, from bcftools stats files.

Outputs: $QC_DIR/genome_tstv_summary.tsv, $FIG_DIR/tstv_by_chromosome.png
"""
import csv
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def env(name):
    value = os.environ.get(name)
    if not value:
        sys.exit(f"ERROR: {name} not set - 'source scripts/config.sh' first")
    return value


QC_DIR = Path(env("QC_DIR"))
FIG_DIR = Path(env("FIG_DIR"))
TAG = env("SAMPLE_TAG")
N_SAMPLES = env("N_SAMPLES")
CHROMS = env("CHROMS").split()
FIG_DIR.mkdir(parents=True, exist_ok=True)

records = []
for chrom in CHROMS:
    stats_file = QC_DIR / f"chr{chrom}_{TAG}.stats.txt"
    with stats_file.open() as f:
        rows = [line.split("\t") for line in f if line.startswith("TSTV\t")]
    if len(rows) != 1:
        raise ValueError(f"Expected one TSTV row in {stats_file}")
    ts, tv = int(rows[0][2]), int(rows[0][3])
    records.append({"chromosome": f"chr{chrom}", "transitions": ts,
                    "transversions": tv, "tstv": round(ts / tv, 4)})

total_ts = sum(r["transitions"] for r in records)
total_tv = sum(r["transversions"] for r in records)

with (QC_DIR / "genome_tstv_summary.tsv").open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(records[0]),
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    writer.writerow({"chromosome": "genome", "transitions": total_ts,
                     "transversions": total_tv,
                     "tstv": round(total_ts / total_tv, 4)})

fig, ax = plt.subplots(figsize=(13, 5))
ax.bar([r["chromosome"] for r in records], [r["tstv"] for r in records])
ax.axhline(2.0, color="gray", linestyle="--", label="Expected WGS level ~2.0")
ax.set_title(f"Transition / transversion ratio by chromosome — {N_SAMPLES} individuals")
ax.set_ylabel("Ts/Tv ratio")
ax.set_ylim(0, 2.6)
ax.tick_params(axis="x", rotation=45)
ax.legend()
ax.grid(axis="y", alpha=0.2)
fig.tight_layout()
fig.savefig(FIG_DIR / "tstv_by_chromosome.png", dpi=200)
plt.close(fig)

print(f"Chromosomes analyzed: {len(records)}")
print(f"Total transitions:   {total_ts:,}")
print(f"Total transversions: {total_tv:,}")
print(f"Genome-wide Ts/Tv:   {total_ts / total_tv:.3f}")
print(f"Saved: {FIG_DIR / 'tstv_by_chromosome.png'}")
