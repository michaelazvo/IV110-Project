"""Validate a metadata panel against VCF sample headers for bcftools +fill-tags."""

import argparse
from collections import Counter
import csv
from pathlib import Path


POPULATIONS = ("AFR", "EUR", "EAS", "SAS", "AMR")
VARIANT_KEY = ("chrom", "pos", "ref", "alt")
COHORTS = (*POPULATIONS, "pooled")
COUNT_COLUMNS = (*VARIANT_KEY, *(f"{pop}_{tag}" for pop in COHORTS for tag in ("AC", "AN")))


def read_sample_ids(path):
    ids = path.read_text(encoding="utf-8-sig").splitlines()
    if not ids or len(set(ids)) != len(ids) or any(not sample or len(sample.split()) != 1 or sample.strip() != sample for sample in ids):
        raise ValueError(f"{path} must contain unique, nonempty sample IDs, one per line")
    return ids


def select_groups(metadata, samples, sample_column, population_column, per_population):
    if len(samples) != len(POPULATIONS) * per_population or len(set(samples)) != len(samples):
        raise ValueError(f"Expected {len(POPULATIONS) * per_population} unique VCF samples, found {len(samples)}")
    with metadata.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not rows.fieldnames or len(set(rows.fieldnames)) != len(rows.fieldnames) or not {sample_column, population_column}.issubset(rows.fieldnames):
            raise ValueError(f"Metadata requires unique headers including {sample_column!r} and {population_column!r}")
        mapping = {}
        for row in rows:
            sample = (row[sample_column] or "").strip()
            if not sample or sample in mapping:
                raise ValueError(f"Missing or duplicate metadata sample ID {sample!r}")
            mapping[sample] = (row[population_column] or "").strip()
    missing = [sample for sample in samples if sample not in mapping]
    if missing:
        raise ValueError(f"Metadata lacks {len(missing)} VCF samples (examples: {', '.join(missing[:5])})")
    groups = [(sample, mapping[sample]) for sample in samples]
    counts = Counter(pop for _, pop in groups)
    if counts != {pop: per_population for pop in POPULATIONS}:
        raise ValueError(f"Expected {per_population} samples in each of {', '.join(POPULATIONS)}, found {dict(counts)}")
    return groups


def check_samples(groups_path, samples_path):
    rows = [line.split("\t") for line in groups_path.read_text(encoding="utf-8").splitlines()]
    if any(len(row) != 2 or row[1] not in POPULATIONS for row in rows):
        raise ValueError(f"Invalid bcftools sample groups in {groups_path}")
    expected = {sample for sample, _ in rows}
    observed = set(read_sample_ids(samples_path))
    if not expected or len(rows) != len(expected) or expected != observed:
        raise ValueError(f"VCF cohort differs from the checked cohort in {samples_path}: "
                         f"{len(expected - observed)} missing, {len(observed - expected)} unexpected sample IDs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="action", required=True)
    make = subparsers.add_parser("build")
    make.add_argument("metadata", type=Path)
    make.add_argument("vcf_samples", type=Path)
    make.add_argument("groups", type=Path)
    make.add_argument("counts", type=Path)
    make.add_argument("--sample-column", default="sample")
    make.add_argument("--population-column", default="super_pop")
    make.add_argument("--per-population", type=int, default=100)
    check = subparsers.add_parser("check")
    check.add_argument("groups", type=Path)
    check.add_argument("vcf_samples", type=Path)
    args = parser.parse_args()
    try:
        if args.action == "build":
            groups = select_groups(args.metadata, read_sample_ids(args.vcf_samples), args.sample_column,
                                   args.population_column, args.per_population)
            with args.groups.open("w", encoding="utf-8", newline="\n") as stream:
                stream.write("".join(f"{sample}\t{pop}\n" for sample, pop in groups))
            with args.counts.open("w", encoding="utf-8", newline="\n") as stream:
                stream.write("population\tn_samples\n" + "".join(f"{pop}\t{args.per_population}\n" for pop in POPULATIONS))
        else:
            check_samples(args.groups, args.vcf_samples)
    except (ValueError, OSError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
