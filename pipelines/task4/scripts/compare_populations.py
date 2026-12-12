"""Step 5: family rankings and window densities in each super-population."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from common import AUTOSOMES, METRICS, inside, merge_intervals, ranks, read_snvs, read_tsv, sum_in, write_tsv

POPULATIONS = ["AFR", "EUR", "EAS", "SAS", "AMR"]


def read_counts(folder, chromosome, region, variants_dir, people):
    """Allele counts of one chromosome, checked against the pooled SNVs of mini-task 1."""
    counts = read_tsv(folder / f"{chromosome}.population_counts.tsv.gz").sort_values("pos", ignore_index=True)
    ac = counts[[f"{p}_AC" for p in POPULATIONS]].to_numpy()
    an = counts[[f"{p}_AN" for p in POPULATIONS]].to_numpy()
    if (an != 2 * people).any():
        raise SystemExit(f"{chromosome}: expected {people} people per population and no missing genotypes")
    pooled = read_snvs(variants_dir, chromosome)
    pooled = pooled[inside(pooled.pos.to_numpy() - 1, region)]
    both = counts.assign(ac=ac.sum(axis=1), an=an.sum(axis=1)).merge(
        pooled, on=["chrom", "pos", "ref", "alt"], how="outer", suffixes=("", "_task1"), validate="one_to_one")
    if not (both.ac.eq(both.ac_task1) & both.an.eq(both.an_task1)).all():
        raise SystemExit(f"{chromosome}: population counts do not add up to the SNVs of mini-task 1")
    return counts.pos.to_numpy() - 1, ac


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("families", "genes", "accessible-cds", "windows", "counts-dir", "variants-dir", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--people", type=int, default=100, help="people per super-population")
    parser.add_argument("--min-bp", type=int, default=10_000, help="rank only windows with at least this much accessible CDS")
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    families = read_tsv(args.families)[["family_id", "family_name", "n_genes", "accessible_bp"]]
    cds = read_tsv(args.accessible_cds).merge(read_tsv(args.genes)[["gene_id", "family_id"]], on="gene_id", validate="many_to_one")
    windows = read_tsv(args.windows)[["window_mb", "chromosome", "start", "end", "accessible_bp"]]
    snv_columns, pi_columns = [f"{p}_snvs" for p in POPULATIONS], [f"{p}_pi" for p in POPULATIONS]
    cds[[*snv_columns, *pi_columns, "repeated"]] = 0.0
    windows[snv_columns] = 0
    chromosomes_n = 2 * args.people
    for chromosome in AUTOSOMES:
        part = cds[cds.chromosome.eq(chromosome)]
        pos, ac = read_counts(args.counts_dir, chromosome, merge_intervals(part[["start", "end"]].to_numpy()), args.variants_dir, args.people)
        segregating = (ac > 0) & (ac < chromosomes_n)
        # pi uses only positions with a single SNV record; the others are left out of its denominator too
        repeated = pd.Series(pos).duplicated(keep=False).to_numpy()
        pi = 2 * ac * (chromosomes_n - ac) / (chromosomes_n * (chromosomes_n - 1)) * ~repeated[:, None]
        cds.loc[part.index, snv_columns] = sum_in(pos, segregating.astype(int), part.start, part.end)
        cds.loc[part.index, pi_columns] = sum_in(pos, pi, part.start, part.end)
        cds.loc[part.index, "repeated"] = sum_in(np.unique(pos[repeated]), np.ones(len(np.unique(pos[repeated]))), part.start, part.end)
        here = windows[windows.chromosome.eq(chromosome)]
        windows.loc[here.index, snv_columns] = sum_in(pos, segregating.astype(int), here.start, here.end)

    sums = cds.groupby("family_id")[[*snv_columns, *pi_columns, "repeated"]].sum().loc[families.family_id].reset_index(drop=True)
    pi_bp = families.accessible_bp - sums.repeated
    one_width = windows[windows.window_mb.eq(windows.window_mb.min())]
    family_tables, window_tables, overview = [], [], []
    for p in POPULATIONS:
        table = families.assign(population=p, segregating_snvs=sums[f"{p}_snvs"].astype(int),
                                snv_per_kb=1000 * sums[f"{p}_snvs"] / families.accessible_bp, pi=sums[f"{p}_pi"] / pi_bp)
        for metric in METRICS:
            table[f"rank_{metric}"] = ranks(table[metric])
        family_tables.append(table)
        table = windows.drop(columns=snv_columns).assign(population=p, segregating_snvs=windows[f"{p}_snvs"])
        table["snv_per_kb"] = 1000 * table.segregating_snvs / table.accessible_bp.where(table.accessible_bp.gt(0))
        table["rank"] = table.snv_per_kb.where(table.accessible_bp.ge(args.min_bp)).groupby(table.window_mb).rank(ascending=False)
        window_tables.append(table)
        overview.append({"population": p, "segregating_snvs": one_width[f"{p}_snvs"].sum(),
                         "snv_per_kb": 1000 * one_width[f"{p}_snvs"].sum() / one_width.accessible_bp.sum(),
                         "pi": sums[f"{p}_pi"].sum() / pi_bp.sum(), "highest_pi_family": family_tables[-1].set_index("family_name").pi.idxmax()})
    correlations = [{"ranking": metric, "population_1": POPULATIONS[i], "population_2": POPULATIONS[j],
                     "spearman_rho": family_tables[i][metric].corr(family_tables[j][metric], method="spearman")}
                    for metric in METRICS for i, j in combinations(range(len(POPULATIONS)), 2)]

    overview = pd.DataFrame(overview)
    write_tsv(overview, args.outdir / "overview.tsv")
    write_tsv(pd.concat(family_tables), args.outdir / "families.tsv")
    write_tsv(pd.concat(window_tables), args.outdir / "windows.tsv")
    write_tsv(pd.DataFrame(correlations), args.outdir / "rank_correlations.tsv")
    print(overview.to_string(index=False))


if __name__ == "__main__":
    main()
