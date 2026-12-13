#!/usr/bin/env python3
"""Gene list of mini-task 2: the genes it actually uses, rebuilt from its result tables with its rules
(PANTHER family, CDS passes the codon check, >= 50 % of the CDS accessible, < 50 % of the gene in a common deletion,
families of >= 3 genes). Input: results/genes_cds_all.tsv and results/genes_deletions.tsv of mini-task 2."""
import argparse
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes-cds", required=True)
    ap.add_argument("--deletions", default="", help="genes_deletions.tsv (optional)")
    ap.add_argument("--del-col", default="", help="column with the share of the gene inside a deletion (auto-detected if omitted)")
    ap.add_argument("--min-accessible", type=float, default=0.5)
    ap.add_argument("--max-deleted", type=float, default=0.5)
    ap.add_argument("--min-genes", type=int, default=3)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    g = pd.read_csv(a.genes_cds, sep="\t", na_values=["NA"])
    need = {"gene_id", "family_id", "cds_ok", "accessible_frac"}
    if not need <= set(g.columns):
        raise SystemExit(f"{a.genes_cds}: missing columns {sorted(need - set(g.columns))}; found {list(g.columns)}")
    keep = g.family_id.notna() & (g.cds_ok == 1) & (g.accessible_frac >= a.min_accessible)
    print(f"genes in the table {len(g)}; with a family and a valid CDS and >= {a.min_accessible:.0%} accessible: {int(keep.sum())}")
    if a.deletions:
        d = pd.read_csv(a.deletions, sep="\t", na_values=["NA"])
        idc = "gene_id" if "gene_id" in d.columns else d.columns[0]
        col = a.del_col
        if not col:
            cand = [c for c in d.columns if c != idc and pd.api.types.is_numeric_dtype(d[c]) and d[c].dropna().between(0, 1).all()
                    and any(k in c.lower() for k in ("frac", "share", "prop", "overlap", "in_del", "deleted"))]
            if len(cand) != 1:
                raise SystemExit(f"cannot tell which column of {a.deletions} is the share of the gene in a deletion; candidates {cand}; "
                                 f"columns {list(d.columns)}. Use --del-col NAME.")
            col = cand[0]
        print(f"deletion share taken from column '{col}' (id column '{idc}')")
        share = g.gene_id.map(d.set_index(idc)[col]).fillna(0)
        keep &= share < a.max_deleted
        print(f"... and < {a.max_deleted:.0%} of the gene in a common deletion: {int(keep.sum())}")
    k = g[keep]
    k = k[k.groupby("family_id")["gene_id"].transform("size") >= a.min_genes]
    open(a.out, "w").write("\n".join(k.gene_id) + "\n")
    print(f"families with >= {a.min_genes} genes: {k.family_id.nunique()} families, {len(k)} genes -> {a.out}")
    print("compare these two numbers with results/summary_cds.txt of mini-task 2")


if __name__ == "__main__":
    main()
