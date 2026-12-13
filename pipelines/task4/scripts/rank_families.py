"""Step 1: common gene set of mini-tasks 1 and 2, and family rankings by SNV density and pi."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from common import AUTOSOMES, METRICS, intersect, ranks, read_snvs, read_tsv, sum_in, write_tsv


def select_genes(task1_path, task2_path, excluded_path, min_accessible):
    """Join both gene tables; 'status' is the first filter a gene fails, or 'used'."""
    task1 = read_tsv(task1_path)[["gene_id", "family_id", "chromosome", "cds_len", "snv"]]
    task2 = read_tsv(task2_path)[["gene_id", "gene_name", "family_id", "family_name", "cds_length", "cds_ok",
                                  "accessible_bp", "accessible_frac", "n_snv", "pi"]]
    genes = task1.merge(task2, on="gene_id", how="outer", suffixes=("_task1", ""), indicator="source", validate="one_to_one")
    in_deletion = genes.gene_id.isin(read_tsv(excluded_path).gene_id)
    genes["status"] = np.select(
        [genes.source.eq("left_only"), genes.source.eq("right_only"), ~genes.chromosome.isin(AUTOSOMES),
         genes.family_id.isna() | genes.family_id.ne(genes.family_id_task1), genes.cds_len.ne(genes.cds_length),
         genes.cds_ok.ne(1), ~genes.accessible_frac.ge(min_accessible), in_deletion],
        ["only_in_task1", "only_in_task2", "not_autosomal", "different_family", "different_cds_length",
         "codon_check_failed", "low_accessibility", "excluded_in_task2"], default="used")
    return genes


def accessible_cds(genes, cds_path, mask_path):
    """CDS pieces of every used gene that lie in the accessibility mask."""
    exons = read_tsv(cds_path)[["gene_id", "chrom", "start", "end"]]
    exons = exons[exons.gene_id.isin(genes.gene_id)].sort_values(["gene_id", "start"])
    exons["start"] -= 1  # GTF coordinates are 1-based and inclusive
    mask = read_tsv(mask_path, header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    pieces = []
    for chromosome in AUTOSOMES:
        ex = exons[exons.chrom.eq(chromosome)]
        row, part = intersect(ex[["start", "end"]].to_numpy(),
                              mask.loc[mask.chrom.eq(chromosome), ["start", "end"]].sort_values("start").to_numpy())
        pieces.append(pd.DataFrame({"gene_id": ex.gene_id.to_numpy()[row], "chromosome": chromosome,
                                    "start": part[:, 0], "end": part[:, 1]}))
    return pd.concat(pieces, ignore_index=True)


def count_segregating(genes, pieces, variants_dir):
    """Count segregating SNVs (0 < AC < AN) per gene and check that both mini-tasks are reproduced."""
    counted = []
    for chromosome in AUTOSOMES:
        snvs, part = read_snvs(variants_dir, chromosome), pieces[pieces.chromosome.eq(chromosome)]
        values = np.column_stack([np.ones(len(snvs)), snvs.ac.gt(0) & snvs.ac.lt(snvs.an),
                                  2 * snvs.ac * (snvs.an - snvs.ac) / (snvs.an * (snvs.an - 1))])
        sums = sum_in(snvs.pos.to_numpy() - 1, values, part.start, part.end)
        counted.append(pd.DataFrame({"gene_id": part.gene_id, "bp": part.end - part.start, "snvs": sums[:, 0],
                                     "segregating_snvs": sums[:, 1], "pi_sum": sums[:, 2]}))
    counted = pd.concat(counted).groupby("gene_id").sum().reindex(genes.gene_id)
    agrees = (np.array_equal(counted.bp, genes.accessible_bp) and np.array_equal(counted.snvs, genes.n_snv)
              and np.allclose(counted.pi_sum / counted.bp, genes.pi, rtol=6e-6, atol=1e-12))
    if not agrees:
        raise SystemExit("accessible bases, SNV counts or pi differ between the mini-task 1 SNVs and the mini-task 2 table")
    return counted.segregating_snvs.astype(int).to_numpy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("task1-families", "task1-genes", "task2-families", "task2-genes", "task2-excluded",
                 "cds-intervals", "variants-dir", "mask", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--min-genes", type=int, default=3)
    parser.add_argument("--min-accessible", type=float, default=0.5)
    parser.add_argument("--top-n", type=int, default=15)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    genes = select_genes(args.task1_genes, args.task2_genes, args.task2_excluded, args.min_accessible)
    used = genes[genes.status.eq("used")].copy()
    pieces = accessible_cds(used, args.cds_intervals, args.mask)
    used["segregating_snvs"] = count_segregating(used, pieces, args.variants_dir)

    # Pool each family: all variants / all accessible bases
    used["pi_sum"] = used.pi * used.accessible_bp
    families = used.groupby("family_id").agg(
        family_name=("family_name", "first"), n_genes=("gene_id", "size"), accessible_bp=("accessible_bp", "sum"),
        segregating_snvs=("segregating_snvs", "sum"), pi_sum=("pi_sum", "sum")).reset_index()
    families = families[families.n_genes.ge(args.min_genes)]
    families["snv_per_kb"] = 1000 * families.segregating_snvs / families.accessible_bp
    families["pi"] = families.pop("pi_sum") / families.accessible_bp
    for metric in METRICS:
        families[f"rank_{metric}"] = ranks(families[metric])

    # Original values and ranks of mini-tasks 1 and 2, to see what the common gene set changes
    for path, metric, name in [(args.task1_families, "snv_per_kb", "task1_snv_per_kb"), (args.task2_families, "pi", "task2_pi")]:
        original = read_tsv(path)[["family_id", "n_genes", metric]].query("n_genes >= @args.min_genes")
        original = original.drop(columns="n_genes").rename(columns={metric: name})
        original[f"rank_{name}"] = ranks(original[name])
        families = families.merge(original, on="family_id", how="left", validate="one_to_one")
    families = families.sort_values(["rank_pi", "family_id"])

    genes.loc[genes.status.eq("used") & ~genes.family_id.isin(families.family_id), "status"] = "family_too_small"
    genes = genes.merge(used[["gene_id", "segregating_snvs"]].astype({"segregating_snvs": "Int64"}), on="gene_id", how="left")
    genes["gene_name"] = genes.gene_name.fillna("")
    final = genes[genes.status.eq("used")]

    n, total = args.top_n, len(families)
    both = {end: families[(families.rank_snv_per_kb <= n) & (families.rank_pi <= n) if end == "highest" else
                          (families.rank_snv_per_kb > total - n) & (families.rank_pi > total - n)] for end in ("highest", "lowest")}
    rho = families.snv_per_kb.corr(families.pi, method="spearman")
    summary = [f"{len(final)} genes in {total} families", f"Spearman rho between SNV density and pi: {rho:.3f}",
               *(f"families among the {n} {end} in both rankings ({len(t)}): {', '.join(t.family_name)}" for end, t in both.items()),
               "", "genes by filter:", genes.status.value_counts().to_string()]
    write_tsv(families, args.outdir / "families.tsv")
    write_tsv(genes[["gene_id", "gene_name", "family_id", "chromosome", "status", "accessible_bp", "segregating_snvs"]],
              args.outdir / "genes.tsv")
    write_tsv(pieces[pieces.gene_id.isin(final.gene_id)], args.outdir / "accessible_cds.tsv.gz")
    (args.outdir / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
    print("\n".join(summary[:2]))


if __name__ == "__main__":
    main()
