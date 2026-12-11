
import csv
import re
from pathlib import Path
from collections import Counter, defaultdict

BASE = Path("/storage/brno2/home/dusky_v/iv110-shared")
ANNOT = BASE / "data/annotations"
QC = BASE / "qc"
QC.mkdir(exist_ok=True)

MASTER = ANNOT / "master_annotation_table.tsv"
HGNC = ANNOT / "hgnc_complete_set.txt"
PANTHER = ANNOT / "PTHR19.0_human"

REPORT = QC / "gene_family_validation.tsv"
SUMMARY = QC / "gene_family_validation_summary.txt"

# 1. Read HGNC: Ensembl gene ID -> HGNC identifiers
ensembl_to_hgnc = defaultdict(set)

with HGNC.open(newline="") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        ensembl = row["ensembl_gene_id"].strip()
        hgnc = row["hgnc_id"].strip()

        if re.fullmatch(r"ENSG\d+", ensembl) and hgnc:
            ensembl_to_hgnc[ensembl].add(hgnc)

# 2. Read PANTHER: HGNC identifier -> family IDs
hgnc_to_panther = defaultdict(set)

with PANTHER.open(newline="") as f:
    for row in csv.reader(f, delimiter="\t"):
        if len(row) < 5:
            continue

        match = re.search(r"HGNC=(\d+)", row[0])
        family = row[3].split(":")[0].strip()

        if match and re.fullmatch(r"PTHR\d+", family):
            hgnc_to_panther["HGNC:" + match.group(1)].add(family)

# 3. Examine protein-coding genes in our master table
results = []
counts = Counter()
examples = defaultdict(list)

with MASTER.open(newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for gene in reader:
        if gene["gene_type"] != "protein_coding":
            continue

        gene_id = gene["gene_id_base"]
        hgnc_ids = ensembl_to_hgnc.get(gene_id, set())

        families = set()
        for hgnc_id in hgnc_ids:
            families.update(hgnc_to_panther.get(hgnc_id, set()))

        status = gene["mapping_status"]

        if not hgnc_ids:
            reason = "no_hgnc_mapping"
        elif not families:
            reason = "no_panther_family"
        elif len(families) > 1:
            reason = "multiple_panther_families"
        elif status == "matched":
            reason = "matched"
        else:
            reason = "mapping_discrepancy"

        counts[reason] += 1

        if len(examples[reason]) < 5:
            examples[reason].append(gene["gene_name"])

        results.append({
            "gene_id": gene["gene_id"],
            "gene_name": gene["gene_name"],
            "chromosome": gene["chromosome"],
            "hgnc_ids": ";".join(sorted(hgnc_ids)) or "NA",
            "panther_families": ";".join(sorted(families)) or "NA",
            "master_status": status,
            "validation_reason": reason,
        })

# 4. Save a detailed gene-by-gene report
columns = [
    "gene_id", "gene_name", "chromosome",
    "hgnc_ids", "panther_families",
    "master_status", "validation_reason"
]

with REPORT.open("w", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=columns,
        delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(results)

# 5. Print and save summary
lines = [
    "=== Protein-coding gene-family validation ===",
    f"Total protein-coding genes: {len(results):,}",
]

for reason in [
    "matched",
    "no_hgnc_mapping",
    "no_panther_family",
    "multiple_panther_families",
    "mapping_discrepancy",
]:
    lines.append(f"{reason}: {counts[reason]:,}")
    lines.append(f"  Examples: {', '.join(examples[reason]) or 'None'}")

lines.extend([
    f"Detailed report: {REPORT}",
    f"Summary: {SUMMARY}",
])

SUMMARY.write_text("\n".join(lines) + "\n")
print("\n".join(lines))
