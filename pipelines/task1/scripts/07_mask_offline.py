#!/usr/bin/env python3
"""OFFLINE: apply the accessibility mask to a FINISHED unmasked run - no VCF, GTF, annotation table or cluster needed.
Input : <run>/genes/selected_genes.tsv, <run>/genes/cds_intervals.tsv, <run>/variants/chrN.snv.tsv.gz  (+ the mask BED)
Output: the same folder layout in <outdir>, so steps 03-06 run on it unchanged.
Why it works: the unmasked run already holds every CDS SNV; the mask only removes CDS parts, so it is a subset."""
import argparse, importlib.util, os, glob
import numpy as np, pandas as pd


def load_prep_module():
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_prepare_genes.py")
    spec = importlib.util.spec_from_file_location("prep", p); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def load_apply_mask():
    return load_prep_module().apply_mask


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="OUT directory of the finished unmasked run")
    ap.add_argument("--mask", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--gene-list", default="", help="keep only genes listed in this file")
    ap.add_argument("--exclude-genes", default="", help="drop genes listed in this file")
    ap.add_argument("--min-accessible", type=float, default=0.5)
    ap.add_argument("--min-family-size", type=int, default=3)
    a = ap.parse_args()
    G = os.path.join(a.outdir, "genes"); V = os.path.join(a.outdir, "variants"); os.makedirs(G, exist_ok=True); os.makedirs(V, exist_ok=True)
    genes = pd.read_csv(f"{a.run}/genes/selected_genes.tsv", sep="\t"); cds = pd.read_csv(f"{a.run}/genes/cds_intervals.tsv", sep="\t")
    apply_mask = load_apply_mask()
    prep = load_prep_module()
    g0 = genes
    if a.gene_list:
        g0 = g0[prep.base_id(g0.gene_id).isin(prep.read_ids(a.gene_list))]
    if a.exclude_genes:
        g0 = g0[~prep.base_id(g0.gene_id).isin(prep.read_ids(a.exclude_genes))]

    full = cds.assign(l=cds.end - cds.start + 1).groupby("gene_id").l.sum()
    cm = apply_mask(cds, a.mask)
    acc = cm.assign(l=cm.end - cm.start + 1).groupby("gene_id").l.sum().reindex(full.index).fillna(0)
    frac = acc / full
    log = [("genes in the unmasked run", len(genes), genes.family_id.nunique())]
    log.append(("after --gene-list / --exclude-genes", len(g0), g0.family_id.nunique()))
    d = g0[g0.gene_id.map(frac).fillna(0) >= a.min_accessible]
    log.append((f">= {a.min_accessible:.0%} of CDS accessible (mask)", len(d), d.family_id.nunique()))
    d = d[d.groupby("family_id")["gene_id"].transform("size") >= a.min_family_size].copy()
    log.append((f"family size after mask >= {a.min_family_size}", len(d), d.family_id.nunique()))
    for t, n, f in log: print(f"{t:55s} genes={n:6d} families={f:5d}")
    d["cds_accessible_frac"] = d.gene_id.map(frac).round(4); d["cds_len_masked"] = d.gene_id.map(acc).astype(int)
    cm = cm[cm.gene_id.isin(d.gene_id)]
    d.to_csv(f"{G}/selected_genes.tsv", sep="\t", index=False); cm.to_csv(f"{G}/cds_intervals.tsv", sep="\t", index=False)
    o = cm.assign(c=cm.chrom.str.replace("chr", "").astype(int)).sort_values(["c", "start"])
    pd.DataFrame({"chrom": o.chrom, "start": o.start - 1, "end": o.end, "gene_id": o.gene_id}).to_csv(f"{G}/cds_regions.bed", sep="\t", header=False, index=False)
    pd.DataFrame([{"step": t, "n_genes": n, "n_families": f} for t, n, f in log]).to_csv(f"{G}/filter_report.tsv", sep="\t", index=False)
    pd.DataFrame([{"genes_before": len(genes), "genes_after": len(d), "mean_accessible_fraction_all": round(float(frac.mean()), 4),
                   "cds_bp_before": int(full.sum()), "cds_bp_after_mask": int(acc.sum())}]).to_csv(f"{G}/mask_report.tsv", sep="\t", index=False)

    tot_b = tot_a = 0
    for f in sorted(glob.glob(f"{a.run}/variants/chr*.snv.tsv.gz")):
        name = os.path.basename(f); ch = name.split(".")[0]
        v = pd.read_csv(f, sep="\t", header=None, dtype=str, na_values=[]); pos = pd.to_numeric(v[1]).to_numpy(np.int64)
        e = cm[cm.chrom == ch]; keep = np.zeros(len(v), dtype=bool)
        if len(e):
            order = np.argsort(pos, kind="mergesort"); sp = pos[order]
            lo = np.searchsorted(sp, e.start.to_numpy(), "left"); hi = np.searchsorted(sp, e.end.to_numpy(), "right")
            diff = np.bincount(lo, minlength=len(sp) + 1) - np.bincount(hi, minlength=len(sp) + 1)
            keep[order] = np.cumsum(diff)[:len(sp)] > 0
        v[keep].to_csv(f"{V}/{name}", sep="\t", header=False, index=False, compression="gzip")
        tot_b += len(v); tot_a += int(keep.sum())
    print(f"variants: {tot_b:,} -> {tot_a:,} after the mask")


if __name__ == "__main__":
    main()
