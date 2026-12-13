#!/usr/bin/env python3
"""Gene-level comparison with mini-task 2. With the same mask and the same genes the two pipelines must agree EXACTLY:
SNVs in accessible CDS bases (n_snv), accessible bases, pi and Watterson's theta per base."""
import argparse, sys
import numpy as np, pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mine", required=True, help="results/gene_counts.tsv of mini-task 1")
    ap.add_argument("--task2", required=True, help="results/genes_cds_all.tsv of mini-task 2")
    ap.add_argument("--n-alleles", type=int, default=1000)
    a = ap.parse_args()
    m = pd.read_csv(a.mine, sep="\t"); t = pd.read_csv(a.task2, sep="\t", na_values=["NA"])
    a_n = sum(1.0 / i for i in range(1, a.n_alleles))
    m = m.assign(pi_mine=m.sum_het / m.cds_len, theta_mine=m.snv / a_n / m.cds_len)
    j = m[["gene_id", "snv", "cds_len", "pi_mine", "theta_mine"]].merge(t[["gene_id", "n_snv", "accessible_bp", "pi", "theta"]], on="gene_id")
    print(f"genes: mini-task 1 {len(m)}, mini-task 2 {len(t)}, in both {len(j)}")
    close = lambda x, y: np.isclose(x.astype(float), y.astype(float), rtol=1e-5, atol=1e-12, equal_nan=True)
    ok = {"SNV count": j.snv == j.n_snv, "accessible bases": j.cds_len == j.accessible_bp, "pi per base": close(j.pi_mine, j.pi), "theta per base": close(j.theta_mine, j.theta)}
    for k, v in ok.items():
        print(f"{k:18s}: identical for {int(v.sum())} of {len(j)} genes")
    allok = np.all([v.all() for v in ok.values()])
    if not allok:
        bad = j[~np.all([v for v in ok.values()], axis=0)]
        print("\nfirst differences:"); print(bad.head(10).to_string(index=False))
    print("\nRESULT:", "all genes in both tables agree" if allok and len(j) else "DIFFERENCES found (or no common genes): check mask file, gene list, SNV definition")
    sys.exit(0)


if __name__ == "__main__":
    main()
