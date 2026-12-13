#!/usr/bin/env python3
"""STEP 1 - choose the genes that enter the analysis and build the files the later steps need.
Outputs (in <outdir>/genes/): selected_genes.tsv, cds_regions.bed, cds_intervals.tsv, filter_report.tsv"""
import argparse, gzip, os, re
import numpy as np
import pandas as pd

KEEP = ["gene_id", "gene_name", "chromosome", "start", "end", "strand", "family_id", "family_name",
        "family_size", "gene_length", "canonical_transcript_id", "cds_length", "gc_gene", "gc_cds",
        "n_fraction_gene"]
TX = re.compile(r'transcript_id "([^"]+)"')


def strip_ver(s):
    return s.str.replace(r"\.\d+$", "", regex=True)


def read_ids(path):
    """gene IDs from a text file (one per line, '#' comments allowed); the Ensembl version suffix is ignored"""
    with open(path) as fh:
        return {l.strip().split(".")[0] for l in fh if l.strip() and not l.startswith("#")}


def base_id(series):
    return series.str.replace(r"\.\d+$", "", regex=True)


def apply_mask(cds, path):
    """Keep only the part of every CDS exon that lies in the accessibility mask.
    Mask = BED (0-based, half-open) of ACCESSIBLE positions (1000 Genomes GRCh38 strict mask)."""
    m = pd.read_csv(path, sep="\t", header=None, comment="#", usecols=[0, 1, 2], names=["c", "s", "e"], dtype=str)
    m["s"] = pd.to_numeric(m.s, errors="coerce"); m["e"] = pd.to_numeric(m.e, errors="coerce"); m = m.dropna()
    m["c"] = m.c.str.replace(r"^chr", "", regex=True)
    mk = {}
    for c, g in m.groupby("c"):
        g = g.sort_values("s"); s_ = g.s.to_numpy(np.int64); e_ = g.e.to_numpy(np.int64)
        brk = np.r_[True, s_[1:] > np.maximum.accumulate(e_)[:-1]]          # merge overlapping intervals
        mk[c] = (s_[brk], np.maximum.reduceat(e_, np.flatnonzero(brk)))
    out = []
    for gid, ch, st, en in cds.itertuples(index=False):
        key = ch[3:] if ch.startswith("chr") else ch
        if key not in mk:
            continue
        ms, me = mk[key]; s0, e0 = st - 1, en                                 # to 0-based half-open
        j = int(np.searchsorted(me, s0, side="right"))
        while j < len(ms) and ms[j] < e0:
            a_, b_ = max(s0, ms[j]), min(e0, me[j])
            if b_ > a_:
                out.append((gid, ch, a_ + 1, b_))                             # back to 1-based inclusive
            j += 1
    return pd.DataFrame(out, columns=["gene_id", "chrom", "start", "end"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-family-size", type=int, default=3)
    ap.add_argument("--max-n-fraction", type=float, default=0.05)
    ap.add_argument("--gene-list", default="", help="keep only genes listed in this file (e.g. the final gene list of mini-task 2)")
    ap.add_argument("--exclude-genes", default="", help="drop genes listed in this file (e.g. genes in common deletions)")
    ap.add_argument("--mask", default="", help="BED of accessible positions (1000G GRCh38 strict mask); empty = no mask")
    ap.add_argument("--min-accessible", type=float, default=0.5, help="keep genes with at least this fraction of CDS accessible")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    df = pd.read_csv(a.annotation, sep="\t", na_values=["NA"], low_memory=False)
    assert df.gene_id.is_unique, "gene_id should be unique (one row per gene)"
    report = []

    def step(label, d):
        report.append({"step": label, "n_genes": len(d), "n_families": d["family_id"].nunique()})
        print(f"{label:55s} genes={len(d):6d} families={d['family_id'].nunique():5d}")

    step("0. all genes chr1-22", df)
    d = df[df.gene_type == "protein_coding"];            step("1. gene_type == protein_coding", d)
    d = d[d.mapping_status == "matched"];                step("2. mapping_status == matched (has PANTHER family)", d)
    # missing values (NA) in any column we need -> the gene is skipped, not guessed
    req = ["gene_id", "chromosome", "start", "end", "family_id", "family_size", "cds_length",
           "n_fraction_gene", "canonical_transcript_id"]
    d = d.dropna(subset=req);                            step("2b. no NA in required columns", d)
    d = d[d.n_fraction_gene < a.max_n_fraction];         step(f"3. n_fraction_gene < {a.max_n_fraction}", d)
    d = d[d.cds_length > 0];                             step("4. cds_length > 0", d)
    d = d[d.family_size >= a.min_family_size];           step(f"5. family_size (original) >= {a.min_family_size}", d)
    # family size AFTER gene-level filters: a family can shrink when members are removed above
    kept = d.groupby("family_id")["gene_id"].transform("size")
    d = d[kept >= a.min_family_size].copy();             step(f"6. family size after filters >= {a.min_family_size}", d)
    if a.gene_list:
        d = d[base_id(d.gene_id).isin(read_ids(a.gene_list))];      step("6a. only genes from --gene-list", d)
    if a.exclude_genes:
        d = d[~base_id(d.gene_id).isin(read_ids(a.exclude_genes))]; step("6a. without genes from --exclude-genes", d)

    # CDS exons of the Ensembl canonical transcript from the GTF (1-based inclusive, like VCF POS)
    canon = dict(zip(strip_ver(d.canonical_transcript_id), d.gene_id))
    rows = []
    with gzip.open(a.gtf, "rt") as fh:
        for line in fh:
            if "\tCDS\t" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            m = TX.search(f[8])
            g = canon.get(m.group(1).split(".")[0]) if m else None
            if g is not None:
                rows.append((g, f[0], int(f[3]), int(f[4])))
    cds = pd.DataFrame(rows, columns=["gene_id", "chrom", "start", "end"]).drop_duplicates()
    cds_full = cds.copy()                      # unmasked CDS, used for the length check against the annotation table
    frac = acc_len = None
    if a.mask:
        full_len = cds_full.assign(l=cds_full.end - cds_full.start + 1).groupby("gene_id").l.sum()
        cds = apply_mask(cds_full, a.mask)
        acc_len = cds.assign(l=cds.end - cds.start + 1).groupby("gene_id").l.sum().reindex(full_len.index).fillna(0)
        frac = acc_len / full_len
        before = len(d)
        d = d[d.gene_id.map(frac).fillna(0) >= a.min_accessible];   step(f"6b. >= {a.min_accessible:.0%} of CDS accessible (mask)", d)
        d = d.assign(cds_accessible_frac=d.gene_id.map(frac).round(4), cds_len_masked=d.gene_id.map(acc_len).astype(int))
        pd.DataFrame([{"genes_before": before, "genes_after": len(d), "mean_accessible_fraction_all": round(float(frac.mean()), 4),
                       "cds_bp_before": int(full_len.sum()), "cds_bp_after_mask": int(acc_len.sum())}]).to_csv(f"{a.outdir}/mask_report.tsv", sep="\t", index=False)

    # genes without any CDS in the GTF cannot be analysed -> drop, then re-check family size
    n_missing = (~d.gene_id.isin(cds.gene_id)).sum()
    d = d[d.gene_id.isin(cds.gene_id)];                  step("7. CDS exons found in GTF", d)
    kept = d.groupby("family_id")["gene_id"].transform("size")
    d = d[kept >= a.min_family_size].copy();             step(f"8. family size after step 7 >= {a.min_family_size}", d)
    cds = cds[cds.gene_id.isin(d.gene_id)]

    d[KEEP + (["cds_accessible_frac", "cds_len_masked"] if a.mask else [])].to_csv(f"{a.outdir}/selected_genes.tsv", sep="\t", index=False)
    pd.DataFrame(report).to_csv(f"{a.outdir}/filter_report.tsv", sep="\t", index=False)
    cds.to_csv(f"{a.outdir}/cds_intervals.tsv", sep="\t", index=False)
    # BED = 0-based, half-open -> start-1 (TSV/VCF/GTF are 1-based, inclusive). Only CDS regions are analysed.
    o = cds.assign(c=cds.chrom.str.replace("chr", "").astype(int)).sort_values(["c", "start"])
    pd.DataFrame({"chrom": o.chrom, "start": o.start - 1, "end": o.end, "gene_id": o.gene_id}) \
        .to_csv(f"{a.outdir}/cds_regions.bed", sep="\t", header=False, index=False)

    # QC: does the CDS length from the GTF agree with cds_length in the annotation table?
    cdsq = cds_full[cds_full.gene_id.isin(d.gene_id)]
    L = cdsq.assign(l=cdsq.end - cdsq.start + 1).groupby("gene_id").l.sum()
    chk = d.set_index("gene_id").cds_length.to_frame().join(L.rename("gtf_len"))
    miss = chk.gtf_len.isna().sum()
    diff = (chk.gtf_len - chk.cds_length).abs()
    print(f"\nCDS QC: (genes dropped for missing CDS = {n_missing}); remaining without CDS = {miss}; exact length match = {(diff == 0).mean():.3f}; "
          f"within 3 bp (stop codon) = {(diff <= 3).mean():.3f}")


if __name__ == "__main__":
    main()
