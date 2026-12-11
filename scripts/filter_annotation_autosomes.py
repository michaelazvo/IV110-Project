#!/usr/bin/env python3
"""
Keep only genes on autosomes (chr1-22) from the master annotation table.

The full table is left untouched; a filtered copy is written next to it:
    data/annotations/master_annotation_table.tsv            (all chromosomes)
    data/annotations/master_annotation_table_autosomes.tsv  (chr1-22 only)

chrX, chrY and chrM are excluded (team decision: chrX is not analysed).
Light step (~78k rows) -> fine to run on the frontend:
    python3 /storage/brno2/home/dusky_v/iv110-shared/scripts/filter_annotation_autosomes.py
"""
import csv
import os
from collections import Counter
from pathlib import Path

PROJECT = Path(os.environ.get("PROJECT", "/storage/brno2/home/dusky_v/iv110-shared"))
ANNOT = PROJECT / "data/annotations"
INPUT = ANNOT / "master_annotation_table.tsv"
OUTPUT = ANNOT / "master_annotation_table_autosomes.tsv"
SUMMARY = PROJECT / "qc/annotation_autosomes_summary.txt"

AUTOSOMES = {f"chr{i}" for i in range(1, 23)}

kept, removed = Counter(), Counter()

with INPUT.open(newline="") as src, OUTPUT.with_suffix(".tmp").open("w", newline="") as dst:
    reader = csv.DictReader(src, delimiter="\t")
    writer = csv.DictWriter(dst, fieldnames=reader.fieldnames,
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()

    for row in reader:
        chrom = row["chromosome"]
        if chrom in AUTOSOMES:
            writer.writerow(row)
            kept["genes"] += 1
            if row["gene_type"] == "protein_coding":
                kept["protein_coding"] += 1
                if row["mapping_status"] == "matched":
                    kept["protein_coding_matched"] += 1
        else:
            removed[chrom] += 1

OUTPUT.with_suffix(".tmp").replace(OUTPUT)

pc = kept["protein_coding"]
coverage = 100 * kept["protein_coding_matched"] / pc if pc else 0.0
lines = [
    "=== Annotation table: autosomes only (chr1-22) ===",
    f"Input:  {INPUT}",
    f"Output: {OUTPUT}",
    f"Genes kept: {kept['genes']:,}",
    f"Protein-coding kept: {pc:,}",
    f"Protein-coding with PANTHER family: {kept['protein_coding_matched']:,} ({coverage:.2f}%)",
    "Genes removed by chromosome: "
    + ", ".join(f"{c} {n:,}" for c, n in sorted(removed.items())),
]
SUMMARY.parent.mkdir(parents=True, exist_ok=True)
SUMMARY.write_text("\n".join(lines) + "\n")
print("\n".join(lines))
