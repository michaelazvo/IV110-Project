import csv
from collections import Counter
from pathlib import Path

BASE = Path("/storage/brno2/home/dusky_v/iv110-shared")
INPUT = BASE / "data/annotations/master_annotation_table.tsv"
REPORT = BASE / "qc/annotation_validation_summary.txt"

# Autosomes only - chrX is not analysed (team decision).
ANALYZED = {f"chr{i}" for i in range(1, 23)}

counts = Counter()
gene_ids = set()
errors = []

with INPUT.open(newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row_number, row in enumerate(reader, start=2):
        counts["total_genes"] += 1

        gene_id = row["gene_id"]
        chrom = row["chromosome"]
        start = int(row["start"])
        end = int(row["end"])
        status = row["mapping_status"]
        family = row["family_id"]

        if gene_id in gene_ids:
            errors.append(f"Row {row_number}: duplicate {gene_id}")
        gene_ids.add(gene_id)

        if start < 1 or end < start:
            errors.append(f"Row {row_number}: invalid coordinates")

        if chrom in ANALYZED:
            counts["genes_on_analyzed_chromosomes"] += 1
        else:
            counts["genes_outside_analyzed_chromosomes"] += 1

        counts[f"status_{status}"] += 1

        if status == "matched" and not family.startswith("PTHR"):
            errors.append(f"Row {row_number}: invalid family ID")

        if status == "unmatched" and family != "NA":
            errors.append(f"Row {row_number}: unexpected family assignment")

        if row["gene_type"] == "protein_coding":
            counts["protein_coding"] += 1
            if status == "matched":
                counts["protein_coding_matched"] += 1

coverage = (
    100 * counts["protein_coding_matched"]
    / counts["protein_coding"]
)

lines = [
    "=== Annotation validation ===",
    f"Total genes: {counts['total_genes']:,}",
    f"Protein-coding genes: {counts['protein_coding']:,}",
    f"Protein-coding matched: {counts['protein_coding_matched']:,}",
    f"Protein-coding coverage: {coverage:.2f}%",
    f"Genes on analyzed chromosomes: {counts['genes_on_analyzed_chromosomes']:,}",
    f"Genes outside analyzed chromosomes: {counts['genes_outside_analyzed_chromosomes']:,}",
    f"Validation errors: {len(errors)}",
]

lines.extend(errors[:20])

REPORT.write_text("\n".join(lines) + "\n")
print("\n".join(lines))

if errors:
    raise SystemExit("Annotation validation failed")

