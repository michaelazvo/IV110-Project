#!/usr/bin/env python3
"""Collect the SN section of every chromosome's bcftools stats into one table.

Output: $QC_DIR/genome_qc_summary.tsv (needs config.sh variables).
"""
import csv
import os
import sys
from pathlib import Path


def env(name):
    value = os.environ.get(name)
    if not value:
        sys.exit(f"ERROR: {name} not set - 'source scripts/config.sh' first")
    return value


QC_DIR = Path(env("QC_DIR"))
TAG = env("SAMPLE_TAG")
N_SAMPLES = int(env("N_SAMPLES"))
CHROMS = env("CHROMS").split()
OUTPUT = QC_DIR / "genome_qc_summary.tsv"

METRICS = {
    "number of samples:": "samples",
    "number of records:": "total_records",
    "number of SNPs:": "snps",
    "number of indels:": "indels",
    "number of others:": "others",
    "number of multiallelic sites:": "multiallelic_sites",
}

rows = []
for chrom in CHROMS:
    path = QC_DIR / f"chr{chrom}_{TAG}.stats.txt"
    if not path.exists():
        raise FileNotFoundError(path)

    row = {"chromosome": f"chr{chrom}"}
    with path.open() as f:
        for line in f:
            if not line.startswith("SN\t"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 4 and parts[2].strip() in METRICS:
                row[METRICS[parts[2].strip()]] = int(parts[3])

    missing = [m for m in METRICS.values() if m not in row]
    if missing:
        raise ValueError(f"{path.name}: missing metrics {missing}")
    if row["samples"] != N_SAMPLES:
        raise ValueError(f"{path.name}: {row['samples']} samples, expected {N_SAMPLES}")
    rows.append(row)

with OUTPUT.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=["chromosome", *METRICS.values()],
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

print(f"Saved: {OUTPUT}")
print(f"Chromosomes: {len(rows)} | samples: {N_SAMPLES}")
print(f"Total variant records: {sum(r['total_records'] for r in rows):,}")
print(f"Total SNP records:     {sum(r['snps'] for r in rows):,}")
print(f"Total indel records:   {sum(r['indels'] for r in rows):,}")
