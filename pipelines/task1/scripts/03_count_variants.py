#!/usr/bin/env python3
"""STEP 3 - count variants in the CDS of every gene, plus the global folded SFS (CDS only).
Genes and variants both use 1-based inclusive coordinates, so no +-1 conversion is needed.
Trick: variants sorted by POS + cumulative sums + binary search = counts for every CDS exon in O(E log V)."""
import argparse, os
import numpy as np, pandas as pd
from common import BIN_EDGES, BIN_LABELS

NB = len(BIN_LABELS)


def cum(x):
    return np.concatenate(([0], np.cumsum(x)))


def window_counts(pos, starts, ends, cs):
    lo = np.searchsorted(pos, starts, side="left")    # first variant with POS >= start
    hi = np.searchsorted(pos, ends, side="right")     # first variant with POS  > end
    return {k: c[hi] - c[lo] for k, c in cs.items()}, lo, hi


def covered(lo, hi, n):
    d = np.bincount(lo, minlength=n + 1) - np.bincount(hi, minlength=n + 1)
    return np.cumsum(d)[:n] > 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", required=True)
    ap.add_argument("--cds", required=True)
    ap.add_argument("--variants-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--chroms", nargs="+", required=True)
    ap.add_argument("--rare", type=float, default=0.01)
    ap.add_argument("--common", type=float, default=0.05)
    ap.add_argument("--n-alleles", type=int, default=1000)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    genes = pd.read_csv(a.genes, sep="\t")
    cds = pd.read_csv(a.cds, sep="\t")
    cds_len = cds.assign(l=cds.end - cds.start + 1).groupby("gene_id").l.sum().rename("cds_len")
    L = a.n_alleles // 2 + 1
    sfs = np.zeros(L, dtype=np.int64)
    parts, chrom_rows = [], []

    for ch in a.chroms:
        c = f"chr{ch}"
        g = genes[genes.chromosome == c].reset_index(drop=True)
        e = cds[cds.chrom == c]
        assert len(e) > 0, f"no CDS intervals on {c}"
        v = pd.read_csv(os.path.join(a.variants_dir, f"{c}.snv.tsv.gz"), sep="\t", header=None,
                        names=["chrom", "pos", "ref", "alt", "ac", "an", "maf_info"],
                        usecols=["pos", "ac", "an", "maf_info"], na_values=["."])
        n_raw = len(v)
        v = v.dropna(subset=["pos", "ac", "an"])      # missing AC/AN (".") -> variant skipped
        v = v[v.an > 0].sort_values("pos", kind="mergesort")
        n_dropped = n_raw - len(v)
        pos = v.pos.to_numpy(np.int64); ac = v.ac.to_numpy(np.int64); an = v.an.to_numpy(np.int64)
        n = len(pos)
        mac = np.minimum(ac, an - ac)                 # minor allele COUNT (integer, exact)
        maf = mac / an                                # = min(AF, 1-AF)
        diff = np.abs(maf - v.maf_info.to_numpy())    # INFO/MAF may be missing -> ignore those in the check
        dev = float(np.nanmax(diff)) if np.isfinite(diff).any() else 0.0
        assert dev < 1e-5, f"{c}: MAF from AC/AN disagrees with INFO/MAF (max diff {dev})"
        if n and an.max() != a.n_alleles:
            print(f"WARNING {c}: AN max = {an.max()} (expected {a.n_alleles})")

        b = np.digitize(maf, BIN_EDGES[1:-1])         # MAF class 0..NB-1
        p_alt = ac / an
        het = 2 * p_alt * (1 - p_alt) * an / (an - 1)    # unbiased expected heterozygosity of the site (-> pi)
        cs = {"snv": cum(np.ones(n, dtype=np.int64)),
              "rare": cum(maf < a.rare),
              "low": cum((maf >= a.rare) & (maf < a.common)),
              "common": cum(maf >= a.common),
              "sum_maf": cum(maf),
              "sum_het": cum(het)}
        for i in range(NB):
            cs[f"bin{i}"] = cum(b == i)

        cc, lo, hi = window_counts(pos, e.start.to_numpy(), e.end.to_numpy(), cs)
        ce = pd.DataFrame({"gene_id": e.gene_id.to_numpy(), **cc}).groupby("gene_id").sum()
        parts.append(g.merge(ce, left_on="gene_id", right_index=True, how="left"))  # exons of one transcript do not overlap

        m = covered(lo, hi, n)                        # variant lies in some selected CDS (counted once)
        sfs += np.bincount(mac[m], minlength=L)[:L]
        chrom_rows.append({"chrom": c, "snv_in_file": n, "snv_in_cds": int(m.sum()), "genes": len(g), "dropped_missing": n_dropped, "max_dev_maf": dev})
        print(f"{c}: {n} SNVs in file, {int(m.sum())} in selected CDS, {len(g)} genes")

    out = pd.concat(parts, ignore_index=True).merge(cds_len, left_on="gene_id", right_index=True, how="left")
    out["snv_per_kb"] = out.snv / (out.cds_len / 1000)          # SNVs per kb of CDS
    out.to_csv(f"{a.outdir}/gene_counts.tsv", sep="\t", index=False)
    pd.DataFrame({"mac": np.arange(L), "n_cds": sfs}).to_csv(f"{a.outdir}/sfs.tsv", sep="\t", index=False)
    pd.DataFrame(chrom_rows).to_csv(f"{a.outdir}/chrom_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
