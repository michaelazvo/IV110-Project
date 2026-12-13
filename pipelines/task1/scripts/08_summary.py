#!/usr/bin/env python3
"""Key numbers of a finished run in one place (for slides and report). Prints markdown."""
import argparse, os
import numpy as np, pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(); R = os.path.join(a.outdir, "results")
    f = pd.read_csv(f"{R}/family_summary.tsv", sep="\t"); g = pd.read_csv(f"{R}/gene_counts.tsv", sep="\t"); c = pd.read_csv(f"{R}/chrom_summary.tsv", sep="\t")
    rk = lambda x, y: x.rank().corr(y.rank())
    med = f.snv_per_kb.median()
    print("# Key numbers\n\n| Quantity | Value |\n|---|---|")
    print(f"| genes / families | {len(g):,} / {len(f):,} |")
    print(f"| SNVs in the CDS (dropped for missing values {int(c.dropped_missing.sum())}) | {int(c.snv_in_cds.sum()):,} |")
    print(f"| median density, SNVs per kb of CDS (range) | {med:.2f} ({f.snv_per_kb.min():.2f} - {f.snv_per_kb.max():.2f}) |")
    print(f"| rare / low frequency / common | {f.rare.sum() / f.snv.sum():.1%} / {f.low.sum() / f.snv.sum():.1%} / {f.common.sum() / f.snv.sum():.1%} |")
    print(f"| genes without any SNV | {int((g.snv == 0).sum())} of {len(g):,} |")
    print(f"| Spearman rho, density vs CDS length / number of genes | {rk(f.total_cds_kb, f.snv_per_kb):.2f} / {rk(f.n_genes, f.snv_per_kb):.2f} |")
    print(f"| median pi / theta_W per kb (families) | {f.pi_per_kb.median():.2f} / {f.theta_w_per_kb.median():.2f} |")
    b = pd.cut(f.total_cds_kb, [0, 2, 5, 10, 30, 1e6]); s = f.groupby(b, observed=True).snv_per_kb.agg(["count", "median", "std"]).round(2)
    print("\n## Density by family CDS length (kb)\n\n| CDS (kb) | families | median | SD |\n|---|---|---|---|")
    for k, r in s.iterrows(): print(f"| {k} | {int(r['count'])} | {r['median']} | {r['std']} |")
    for name, d in (("most variable", f.head(10)), ("most conserved", f.tail(10).iloc[::-1])):
        print(f"\n## 10 {name} families (SNVs in total {int(d.snv.sum())}, expected at the median {med * d.total_cds_kb.sum():.0f})\n")
        print("| family | genes | CDS kb | SNVs | expected | SNVs per kb |\n|---|---|---|---|---|---|")
        for _, r in d.iterrows(): print(f"| {r.family_name} | {int(r.n_genes)} | {r.total_cds_kb:.1f} | {int(r.snv)} | {med * r.total_cds_kb:.0f} | {r.snv_per_kb:.1f} |")


if __name__ == "__main__":
    main()
