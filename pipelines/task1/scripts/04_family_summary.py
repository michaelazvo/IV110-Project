#!/usr/bin/env python3
"""STEP 4 - gene level -> PANTHER family level (the grouping unit of the project).
Main metric = POOLED density: sum(CDS variants) / sum(CDS length) over family members (long CDS weigh more,
like one big concatenated coding sequence). We also keep the spread of gene-level densities (median, SD, CV)."""
import argparse
import numpy as np, pandas as pd
from common import BIN_LABELS

NB = len(BIN_LABELS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gene-counts", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-alleles", type=int, default=1000)
    a = ap.parse_args()
    g = pd.read_csv(a.gene_counts, sep="\t")

    bins = [f"bin{i}" for i in range(NB)]
    sums = ["cds_len", "snv", "rare", "low", "common", "sum_maf", "sum_het"] + bins
    fam = g.groupby("family_id").agg(
        family_name=("family_name", "first"), n_genes=("gene_id", "size"),
        n_chromosomes=("chromosome", "nunique"),
        median_gene_density=("snv_per_kb", "median"), sd_gene_density=("snv_per_kb", "std"),
        genes=("gene_name", lambda s: ";".join(sorted(s.astype(str)))),
        **{c: (c, "sum") for c in sums})

    fam["total_cds_kb"] = fam.cds_len / 1000
    fam["snv_per_kb"] = fam.snv / fam.total_cds_kb            # pooled density per kb of CDS
    a_n = sum(1.0 / i for i in range(1, a.n_alleles))                         # Watterson constant for n sequences
    fam["theta_w_per_kb"] = fam.snv_per_kb / a_n                              # segregating sites per kb / a_n
    fam["pi_per_kb"] = fam.sum_het / fam.total_cds_kb                         # nucleotide diversity per kb
    fam["frac_rare"] = fam.rare / fam.snv
    fam["frac_common"] = fam.common / fam.snv
    fam["mean_maf"] = fam.sum_maf / fam.snv
    fam["cv_gene_density"] = fam.sd_gene_density / fam.median_gene_density.replace(0, np.nan)
    fam = fam.sort_values("snv_per_kb", ascending=False)
    fam.insert(0, "rank_density", np.arange(1, len(fam) + 1))      # 1 = most variable
    fam.to_csv(a.out, sep="\t")
    print(f"{len(fam)} families; density per kb: median={fam.snv_per_kb.median():.2f}, "
          f"min={fam.snv_per_kb.min():.2f}, max={fam.snv_per_kb.max():.2f}")


if __name__ == "__main__":
    main()
