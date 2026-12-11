
import csv
import re
from pathlib import Path
from collections import Counter, defaultdict

base = Path("/storage/brno2/home/dusky_v/iv110-shared")
annotations = base / "data/annotations"

genes_file = annotations / "genes_gencode_v50.tsv"
hgnc_file = annotations / "hgnc_complete_set.txt"
panther_file = annotations / "PTHR19.0_human"
output_file = annotations / "master_annotation_table.tsv"

# 1. HGNC ID -> Ensembl gene IDs
hgnc_to_ensembl = defaultdict(set)

with hgnc_file.open() as f:
    reader = csv.DictReader(f, delimiter="\t")

    required = {"hgnc_id", "ensembl_gene_id"}
    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Missing expected HGNC columns")

    for row in reader:
        hgnc_id = row["hgnc_id"].strip()
        ensembl_id = row["ensembl_gene_id"].strip()

        if hgnc_id and re.fullmatch(r"ENSG\d+", ensembl_id):
            hgnc_to_ensembl[hgnc_id].add(ensembl_id)

# 2. PANTHER HGNC ID -> family assignments
hgnc_to_families = defaultdict(set)

with panther_file.open() as f:
    reader = csv.reader(f, delimiter="\t")

    for row in reader:
        if len(row) != 11:
            raise ValueError(
                f"Unexpected PANTHER column count: {len(row)}"
            )

        match = re.search(r"HGNC=(\d+)", row[0])
        if not match:
            continue

        hgnc_id = "HGNC:" + match.group(1)
        subfamily = row[3].strip()
        family_name = row[4].strip()

        if not re.fullmatch(r"PTHR\d+(?::SF\d+)?", subfamily):
            continue

        family_id = subfamily.split(":")[0]

        hgnc_to_families[hgnc_id].add(
            (family_id, subfamily, family_name)
        )

# 3. Join HGNC/PANTHER mappings through Ensembl IDs
ensembl_to_families = defaultdict(set)
ensembl_to_hgnc = defaultdict(set)

for hgnc_id, families in hgnc_to_families.items():
    for ensembl_id in hgnc_to_ensembl.get(hgnc_id, set()):
        ensembl_to_hgnc[ensembl_id].add(hgnc_id)
        ensembl_to_families[ensembl_id].update(families)

# 4. Preserve every GENCODE gene
columns = [
    "gene_id", "gene_id_base", "gene_name",
    "chromosome", "start", "end", "strand", "gene_type",
    "hgnc_id", "family_id", "family_name",
    "subfamily_ids", "mapping_status"
]

stats = Counter()

with genes_file.open() as source, output_file.open(
    "w", newline=""
) as target:
    reader = csv.DictReader(source, delimiter="\t")
    writer = csv.DictWriter(
        target,
        fieldnames=columns,
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()

    for gene in reader:
        ensembl_id = gene["gene_id_base"]

        assignments = ensembl_to_families.get(ensembl_id, set())
        families = {a[0] for a in assignments}
        hgnc_ids = ensembl_to_hgnc.get(ensembl_id, set())

        if len(families) == 1:
            family_id = next(iter(families))
            family_names = {
                a[2] for a in assignments if a[2]
            }
            family_name = (
                next(iter(family_names))
                if len(family_names) == 1 else "NA"
            )
            subfamily_ids = ";".join(
                sorted({a[1] for a in assignments})
            )
            status = "matched"
        elif len(families) > 1:
            family_id = "NA"
            family_name = "NA"
            subfamily_ids = "NA"
            status = "ambiguous"
        else:
            family_id = "NA"
            family_name = "NA"
            subfamily_ids = "NA"
            status = "unmatched"

        writer.writerow({
            **gene,
            "hgnc_id": (
                ";".join(sorted(hgnc_ids)) if hgnc_ids else "NA"
            ),
            "family_id": family_id,
            "family_name": family_name,
            "subfamily_ids": subfamily_ids,
            "mapping_status": status,
        })

        stats["total"] += 1
        stats[status] += 1

        if gene["gene_type"] == "protein_coding":
            stats["protein_coding"] += 1
            if status == "matched":
                stats["protein_coding_matched"] += 1

print("=== Gene-family annotation summary ===")
for key, value in stats.items():
    print(f"{key}: {value:,}")

print(f"Output: {output_file}")
