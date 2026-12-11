
import gzip
import csv
import re
from pathlib import Path
from collections import Counter

base = Path("/storage/brno2/home/dusky_v/iv110-shared")

input_path = base / "data/annotations/gencode.v50.annotation.gtf.gz"
output_path = base / "data/annotations/genes_gencode_v50.tsv"

columns = [
    "gene_id",
    "gene_id_base",
    "gene_name",
    "chromosome",
    "start",
    "end",
    "strand",
    "gene_type",
]

def parse_attributes(text):
    return {
        key: value
        for key, value in re.findall(r'(\S+)\s+"([^"]*)"', text)
    }

counts = Counter()
gene_ids = set()

with gzip.open(input_path, "rt") as source, \
     output_path.open("w", newline="") as target:

    writer = csv.DictWriter(
        target,
        fieldnames=columns,
        delimiter="\t",
    )
    writer.writeheader()

    for line in source:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            raise ValueError("Invalid GTF record")

        chrom, _, feature, start, end, _, strand, _, attr_text = fields

        if feature != "gene":
            continue

        attrs = parse_attributes(attr_text)
        gene_id = attrs["gene_id"]

        if gene_id in gene_ids:
            raise ValueError(f"Duplicate gene ID: {gene_id}")

        gene_ids.add(gene_id)

        # Remove only the numeric Ensembl version suffix.
        gene_id_base = re.sub(r"\.\d+(?=_PAR_Y$|$)", "", gene_id)

        writer.writerow({
            "gene_id": gene_id,
            "gene_id_base": gene_id_base,
            "gene_name": attrs["gene_name"],
            "chromosome": chrom,
            "start": int(start),
            "end": int(end),
            "strand": strand,
            "gene_type": attrs["gene_type"],
        })

        counts["total"] += 1
        counts[attrs["gene_type"]] += 1

if not counts["total"]:
    raise RuntimeError("No genes found in GENCODE file")

print(f"Total genes: {counts['total']:,}")
print(f"Protein-coding genes: {counts['protein_coding']:,}")
print(f"Other gene types: {counts['total'] - counts['protein_coding']:,}")
print(f"Output: {output_path}")
