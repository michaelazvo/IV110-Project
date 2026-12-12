"""Step 2: are genes of the most and least variable families over-represented on a chromosome arm?

Gene-level test: one-sided hypergeometric p-value. It treats genes as independent, which is too
optimistic because genes of one family often lie side by side.
Family-level test (the main result): the same p-value is compared with random sets of whole families.
Both are corrected with Benjamini-Hochberg over all arms, rankings and ends at each cutoff.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

from common import AUTOSOMES, METRICS, read_tsv, write_tsv


def gene_level_test(genes_on_arm, families, cutoff):
    """genes_on_arm: one row per family, one column per arm, values = number of genes."""
    total, arm_genes = genes_on_arm.to_numpy().sum(), genes_on_arm.sum()
    rows = []
    for metric in METRICS:
        for end in ("highest", "lowest"):
            chosen = families.sort_values([metric, "family_id"], ascending=[end == "lowest", True]).family_id.head(cutoff)
            counts = genes_on_arm.loc[chosen]
            selected = counts.to_numpy().sum()
            for arm in genes_on_arm.columns:
                by_family = counts.loc[counts[arm].gt(0), arm].sort_values(ascending=False, kind="stable")
                observed, expected = by_family.sum(), arm_genes[arm] * selected / total
                rows.append({"cutoff": cutoff, "ranking": metric, "end": end, "arm": arm, "arm_genes": arm_genes[arm],
                             "selected_genes": selected, "observed": observed, "expected": expected, "ratio": observed / expected,
                             "families_on_arm": ",".join(f"{family}={n}" for family, n in by_family.items()) or None,
                             "p_gene_level": hypergeom.sf(observed - 1, total, selected, arm_genes[arm])})
    return pd.DataFrame(rows)


def family_level_test(results, genes_on_arm, cutoff, permutations, seed):
    table = genes_on_arm.to_numpy()
    total, arm_genes = table.sum(), table.sum(axis=0)
    rng = np.random.default_rng(seed)
    draws = []
    for start in range(0, permutations, 5_000):
        order = rng.random((min(5_000, permutations - start), len(table)), dtype=np.float32)
        draws.append(table[np.argpartition(order, cutoff - 1, axis=1)[:, :cutoff]].sum(axis=1))
    draws = np.concatenate(draws)
    selected = draws.sum(axis=1)
    p_values = pd.Series(index=results.index, dtype=float)
    for column, arm in enumerate(genes_on_arm.columns):
        # Few distinct (genes on arm, genes selected) pairs occur, so evaluate each one once
        pairs, index = np.unique(np.column_stack([draws[:, column], selected]), axis=0, return_inverse=True)
        null = hypergeom.sf(pairs[:, 0] - 1, total, pairs[:, 1], arm_genes[column])[index.ravel()]
        for row, p in results.loc[results.arm.eq(arm), "p_gene_level"].items():
            p_values[row] = (1 + np.count_nonzero(null <= p * (1 + 1e-9))) / (1 + permutations)
    return p_values


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("families", "genes", "annotation", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--cutoffs", type=int, nargs="+", default=[10, 15, 20, 25], help="families taken from each end of a ranking")
    parser.add_argument("--permutations", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    families, genes = read_tsv(args.families), read_tsv(args.genes).query("status == 'used'")
    genes = genes.merge(read_tsv(args.annotation, usecols=["gene_id", "arm"]), on="gene_id", how="left", validate="one_to_one")
    if not genes.arm.isin(["p", "q"]).all():
        raise SystemExit("some genes have no chromosome arm in the annotation table")
    genes_on_arm = pd.crosstab(genes.family_id, genes.chromosome + genes.arm)
    arms = [chromosome + arm for chromosome in AUTOSOMES for arm in "pq"]
    genes_on_arm = genes_on_arm[[arm for arm in arms if arm in genes_on_arm]]

    tables = []
    for cutoff in args.cutoffs:
        results = gene_level_test(genes_on_arm, families, cutoff)
        results["q_gene_level"] = false_discovery_control(results.p_gene_level)
        results["p_family_level"] = family_level_test(results, genes_on_arm, cutoff, args.permutations, args.seed)
        results["q_family_level"] = false_discovery_control(results.p_family_level)
        tables.append(results)
        print(f"top {cutoff}: {results.q_gene_level.le(0.05).sum()} of {len(results)} tests pass at gene level, "
              f"{results.q_family_level.le(0.05).sum()} at family level", flush=True)
    write_tsv(pd.concat(tables), args.out)


if __name__ == "__main__":
    main()
