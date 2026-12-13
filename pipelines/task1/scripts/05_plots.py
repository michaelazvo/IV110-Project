#!/usr/bin/env python3
"""STEP 5 - figures for mini-task 1 (matplotlib only)."""
import argparse, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import BIN_LABELS

NB = len(BIN_LABELS)


def lab(r, w=42):
    nm = str(r.family_name)
    return (nm[:w] + "…" if len(nm) > w else nm) + f" ({r.n_genes})"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True)
    ap.add_argument("--figdir", required=True)
    ap.add_argument("--n-alleles", type=int, default=1000)
    ap.add_argument("--top", type=int, default=10)
    a = ap.parse_args()
    os.makedirs(a.figdir, exist_ok=True)
    fam = pd.read_csv(f"{a.indir}/family_summary.tsv", sep="\t")
    gen = pd.read_csv(f"{a.indir}/gene_counts.tsv", sep="\t")
    sfs = pd.read_csv(f"{a.indir}/sfs.tsv", sep="\t"); sfs = sfs[sfs.mac >= 1]

    # F1 folded SFS vs neutral expectation
    N = a.n_alleles; i = sfs.mac.to_numpy()
    ref = 1 / i + 1 / (N - i); ref[i == N / 2] /= 2; ref /= ref.sum()
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    ax.loglog(i, sfs.n_cds / sfs.n_cds.sum(), "s-", ms=3, label="SNVs in CDS (observed)")
    ax.loglog(i, ref, "k--", label="neutral, constant size (∝ 1/i + 1/(N−i))")
    ax.set_xlabel("minor allele count (of 1000 alleles)"); ax.set_ylabel("proportion of variants")
    ax.set_title("Folded site-frequency spectrum"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(f"{a.figdir}/F1_sfs.png", dpi=200); plt.close(fig)

    # F2 distributions of density
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    x = gen.snv_per_kb.dropna(); ax[0].hist(x[x <= x.quantile(.995)], bins=60)
    ax[0].set_title("gene level (top 0.5 % not shown)"); ax[0].set_xlabel("SNVs per kb of CDS")
    ax[1].hist(fam.snv_per_kb, bins=50); ax[1].axvline(fam.snv_per_kb.median(), color="k", ls="--")
    ax[1].set_title("family level (pooled)"); ax[1].set_xlabel("SNVs per kb of CDS (family)")
    for z in ax: z.set_ylabel("count")
    fig.tight_layout(); fig.savefig(f"{a.figdir}/F2_density_distributions.png", dpi=200); plt.close(fig)

    # F3 top / bottom families
    t = fam.head(a.top); b = fam.tail(a.top).iloc[::-1]
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), sharex=True)
    for z, d, ttl in ((ax[0], t, "most variable"), (ax[1], b, "most conserved")):
        z.barh([lab(r) for r in d.itertuples()][::-1], d.snv_per_kb.to_numpy()[::-1]); z.set_title(ttl, fontsize=14)
        z.set_xlabel("SNVs per kb of CDS", fontsize=12); z.tick_params(axis="both", labelsize=11)
    fig.tight_layout(); fig.savefig(f"{a.figdir}/F3_top_bottom_families.png", dpi=200); plt.close(fig)

    # F4 confounder check
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ax[0].scatter(fam.total_cds_kb, fam.snv_per_kb, s=6, alpha=.4); ax[0].set_xscale("log")
    ax[0].set_xlabel("family total CDS length (kb)")
    ax[1].scatter(fam.n_genes, fam.snv_per_kb, s=6, alpha=.4); ax[1].set_xscale("log")
    ax[1].set_xlabel("number of genes in family")
    for z in ax:
        z.set_ylabel("SNVs per kb")
    # Spearman = Pearson correlation of ranks (done by hand: pandas method="spearman" needs scipy)
    rho1 = fam.total_cds_kb.rank().corr(fam.snv_per_kb.rank()); rho2 = fam.n_genes.rank().corr(fam.snv_per_kb.rank())
    ax[0].set_title(f"Spearman ρ = {rho1:.2f}"); ax[1].set_title(f"Spearman ρ = {rho2:.2f}")
    fig.tight_layout(); fig.savefig(f"{a.figdir}/F4_density_vs_size.png", dpi=200); plt.close(fig)

    # F5 MAF-class composition: most variable vs most conserved vs all
    cols = [f"bin{k}" for k in range(NB)]
    def prop(d): s = d[cols].sum(); return (s / s.sum()).to_numpy()
    k = min(10, len(fam) // 2); w = .27; xs = np.arange(NB)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.bar(xs - w, prop(fam.head(k)), w, label=f"{k} most variable")
    ax.bar(xs, prop(fam), w, label="all families", color="grey")
    ax.bar(xs + w, prop(fam.tail(k)), w, label=f"{k} most conserved")
    ax.set_xticks(xs); ax.set_xticklabels(BIN_LABELS, rotation=40, ha="right"); ax.set_ylabel("share of the family's SNVs")
    ax.set_xlabel("MAF class"); ax.legend(); fig.tight_layout(); fig.savefig(f"{a.figdir}/F5_maf_classes.png", dpi=200); plt.close(fig)

    print("figures written to", a.figdir)


if __name__ == "__main__":
    main()
