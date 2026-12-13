#!/usr/bin/env python3
# compute_fst.py (v2) - Task 3 bonus: Fst per gene family
#
# Same inputs and filters as compute_pi.py (v5): annotation table,
# GENCODE GTF (canonical transcripts), VCF of 500 individuals with AF
# fields, optional 1000G strict mask. The mask is applied as a GENE-level
# filter (as in task 2): a gene is used only if >= min_accessible
# (default 0.5) of its CDS lies in the mask; SNVs are not position-filtered.
#
# Method (Nei's G_ST per site, aggregated per family):
#   H_S = mean 2p_i(1-p_i) across populations (within-population diversity)
#   H_T = 2 p_bar (1 - p_bar), p_bar = mean p_i (total diversity)
#   Fst = 1 - sum(H_S) / sum(H_T)   (sums over the family's sites)
# Computes the overall 5-population Fst and pairwise Fst for all 10 pairs.
# Fst ~ 0: identical populations; Fst ~ 1: completely different.
#
# Run (in the scripts/ directory):
#   python3 compute_fst.py --chroms 22
#   python3 compute_fst.py --chroms 1 2 3 ... 22 [--mask /path/to/mask.bed]
#
# Output: results/task3/family_fst.tsv (sorted by fst, descending)
#
# Compatible with Python 3.7. No escape sequences.

import argparse
import csv
import glob
import gzip
import os
import subprocess
import sys
from bisect import bisect_right
from collections import defaultdict

import numpy as np

TAB = chr(9)
NL = chr(10)

DEFAULT_SHARED = "/storage/brno2/home/dusky_v/iv110-shared"
DEFAULT_ANN = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "results",
    "master_annotation_table_extended.tsv")

POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
N_ALLELES = 200
MAX_CDS_OVERLAP = 100000

PAIRS = []
for i in range(len(POPS)):
    for j in range(i + 1, len(POPS)):
        PAIRS.append((POPS[i], POPS[j]))

ATTR_RE = None
import re
ATTR_RE = re.compile('(\S+) "([^"]*)"')


def die(msg):
    print("ERROR: " + msg)
    sys.exit(1)


def norm_chrom(c):
    c = str(c).strip()
    return c[3:] if c.startswith("chr") else c


def load_annotation(path):
    canonical_by_gene = {}
    gene_to_fam = {}
    families = {}
    n_kept = 0
    if not os.path.isfile(path):
        die("Annotation table not found: " + path)
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter=TAB)
        for row in reader:
            if row.get("gene_type") != "protein_coding":
                continue
            if row.get("mapping_status") != "matched":
                continue
            fam = (row.get("family_id") or "").strip()
            if not fam or fam == "NA":
                continue
            try:
                fsize = int(row.get("family_size") or 0)
            except ValueError:
                continue
            if fsize < 3:
                continue
            try:
                nfraction = float(row.get("n_fraction_gene") or 0.0)
            except ValueError:
                nfraction = 0.0
            if nfraction >= 0.05:
                continue
            gene_id = (row.get("gene_id_base") or row.get("gene_id") or "").strip()
            gene_id = gene_id.split(".")[0]
            tx = (row.get("canonical_transcript_id") or "").strip()
            if not gene_id or not tx:
                continue
            gname = (row.get("family_name") or "").strip()
            if fam not in families:
                families[fam] = {"name": gname, "genes": set(), "cds_bp": 0}
            if gene_id not in families[fam]["genes"]:
                families[fam]["genes"].add(gene_id)
                canonical_by_gene[gene_id] = tx
                gene_to_fam[gene_id] = fam
                n_kept += 1
    if not canonical_by_gene:
        die("No gene left after the filters: " + path)
    print("Annotation: " + str(n_kept) + " genes in " + str(len(families)) +
          " families after filters")
    return canonical_by_gene, gene_to_fam, families


def find_gtf(shared):
    hits = []
    for pattern in ["data/annotations/*.gtf*", "data/*/*.gtf*", "data/*.gtf*",
                    "*.gtf*"]:
        for p in sorted(glob.glob(os.path.join(shared, pattern))):
            base = os.path.basename(p).lower()
            if "gencode" in base and p not in hits:
                hits.append(p)
    if not hits:
        die("GENCODE GTF not found in " + shared + " - pass --gtf")
    return hits[0]


def load_cds(gtf_path, gene_to_fam, families, canonical_by_gene,
             mask=None, min_accessible=0.5):
    canon_set = set(tx.split(".")[0] for tx in canonical_by_gene.values())
    opener = gzip.open if gtf_path.endswith(".gz") else open
    canon_ivs = defaultdict(list)
    all_ivs = defaultdict(list)
    n_lines = 0
    with opener(gtf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip(NL).split(TAB)
            if len(f) < 9 or f[2] != "CDS":
                continue
            attrs = dict(ATTR_RE.findall(f[8]))
            gid = attrs.get("gene_id", "").split(".")[0]
            if gid not in gene_to_fam:
                continue
            tx = attrs.get("transcript_id", "").split(".")[0]
            iv = (int(f[3]) - 1, int(f[4]))
            chrom = norm_chrom(f[0])
            all_ivs[(gid, chrom)].append(iv)
            if tx in canon_set:
                canon_ivs[(gid, chrom)].append(iv)
            n_lines += 1
    if not all_ivs:
        die("No CDS blocks left from the GTF: " + gtf_path)
    # --- CDS blocks per gene (merged overlaps; canonical or fallback) ---
    gene_blocks = {}
    for (gid, chrom), ivs in all_ivs.items():
        use = list(canon_ivs.get((gid, chrom)) or ivs)
        use.sort()
        merged = []
        for s, e in use:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        gene_blocks[(gid, chrom)] = merged
    # --- gene-level mask filter (task 2 rule) ------------------------
    if mask is not None:
        n_total_genes = len(gene_blocks)
        dropped = set()
        for (gid, chrom), ivs in list(gene_blocks.items()):
            total = sum(e - s for s, e in ivs)
            masked = 0
            m = mask.get(chrom)
            if m is not None and total > 0:
                starts_m, ends_m = m
                for s, e in ivs:
                    i = bisect_right(starts_m, s) - 1
                    if i < 0:
                        i = 0
                    while i < len(starts_m) and starts_m[i] < e:
                        lo = max(s, starts_m[i])
                        hi = min(e, ends_m[i])
                        if hi > lo:
                            masked += hi - lo
                        i += 1
            frac = masked / float(total) if total > 0 else 0.0
            if frac < min_accessible:
                dropped.add(gid)
        for gid in dropped:
            fam = gene_to_fam.pop(gid, None)
            canonical_by_gene.pop(gid, None)
            if fam is not None and fam in families:
                families[fam]["genes"].discard(gid)
        gene_blocks = dict((k, v) for k, v in gene_blocks.items()
                           if k[0] not in dropped)
        dead = [f for f, info in families.items()
                if len(info["genes"]) < 3]
        for f in dead:
            del families[f]
        gene_blocks = dict((k, v) for k, v in gene_blocks.items()
                           if gene_to_fam.get(k[0]) in families)
        print("Mask (gene-level filter as in task 2, >= " +
              str(int(round(min_accessible * 100))) + " % of CDS in mask):")
        print("  genes: kept " + str(n_total_genes - len(dropped)) +
              "/" + str(n_total_genes) + ", dropped " + str(len(dropped)))
        print("  families after the filter (>= 3 usable genes): " +
              str(len(families)))
    # --- merge into family CDS blocks -----------------------------------
    blocks = defaultdict(list)
    for (gid, chrom), ivs in gene_blocks.items():
        blocks[(chrom, gene_to_fam[gid])].extend(ivs)
    intervals = defaultdict(list)
    for (chrom, fam), ivs in blocks.items():
        ivs.sort()
        ms, me = ivs[0]
        for s, e in ivs[1:]:
            if s <= me:
                me = max(me, e)
            else:
                intervals[chrom].append((ms, me, fam))
                families[fam]["cds_bp"] += me - ms
                ms, me = s, e
        intervals[chrom].append((ms, me, fam))
        families[fam]["cds_bp"] += me - ms
    starts = {}
    for chrom, ivs in intervals.items():
        ivs.sort(key=lambda x: x[0])
        starts[chrom] = [iv[0] for iv in ivs]
    n_blocks = sum(len(v) for v in intervals.values())
    print("GTF: " + str(n_lines) + " CDS lines -> " + str(n_blocks) +
          " merged CDS blocks")
    return intervals, starts


def load_mask(path):
    opener = gzip.open if path.endswith(".gz") else open
    mask = defaultdict(list)
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip(NL).split(TAB)
            if len(f) < 3:
                f = line.split()
            if len(f) < 3:
                continue
            try:
                s = int(f[1])
                e = int(f[2])
            except ValueError:
                continue
            if e > s:
                mask[norm_chrom(f[0])].append((s, e))
    out = {}
    for chrom, ivs in mask.items():
        ivs.sort()
        out[chrom] = ([iv[0] for iv in ivs], [iv[1] for iv in ivs])
    print("Mask: " + path + " (" + str(len(out)) + " chromosomes)")
    return out


def in_mask(mask_chrom, pos0):
    starts, ends = mask_chrom
    idx = bisect_right(starts, pos0) - 1
    return idx >= 0 and ends[idx] > pos0


def vcf_path(shared, chrom):
    return os.path.join(shared, "data", "processed", "500samples",
                        "chr" + chrom + "_500samples.vcf.gz")


def process_chromosome(chrom, shared, intervals, starts, fam_hs, fam_ht,
                       fam_snv):
    path = vcf_path(shared, chrom)
    if not os.path.isfile(path):
        print("WARNING: not found " + path + " - skipping")
        return 0
    fmt = TAB.join(["%CHROM", "%POS"] + ["%AF_" + p for p in POPS]) + NL
    p_view = subprocess.Popen(
        ["bcftools", "view", "-m2", "-M2", "-v", "snps", path],
        stdout=subprocess.PIPE, universal_newlines=True)
    p_query = subprocess.Popen(
        ["bcftools", "query", "-f", fmt],
        stdin=p_view.stdout, stdout=subprocess.PIPE, universal_newlines=True)
    p_view.stdout.close()

    ivs = intervals.get(chrom, [])
    chrom_starts = starts.get(chrom, [])
    n_used = 0

    for raw in p_query.stdout:
        f = raw.rstrip(NL).split(TAB)
        if len(f) != len(POPS) + 2:
            continue
        try:
            pos = int(f[1])
        except ValueError:
            continue
        afs = []
        ok = True
        for v in f[2:]:
            try:
                p = float(v)
            except ValueError:
                ok = False
                break
            afs.append(p)
        if not ok:
            continue
        idx = bisect_right(chrom_starts, pos - 1) - 1
        hit_fams = None
        while idx >= 0 and (pos - 1) - ivs[idx][0] <= MAX_CDS_OVERLAP:
            if ivs[idx][1] > pos - 1:
                if hit_fams is None:
                    hit_fams = set()
                hit_fams.add(ivs[idx][2])
            idx -= 1
        if not hit_fams:
            continue
        for fam in hit_fams:
            fam_snv[fam] += 1
            acc_hs = fam_hs[fam]
            acc_ht = fam_ht[fam]
            # overall 5-population
            pbar = sum(afs) / float(len(afs))
            ht = 2.0 * pbar * (1.0 - pbar)
            hs = sum(2.0 * p * (1.0 - p) for p in afs) / float(len(afs))
            if ht > 0.0:
                acc_ht[0] += ht
                acc_hs[0] += hs
            # parove Fst
            k = 0
            for a in range(len(POPS)):
                for b in range(a + 1, len(POPS)):
                    k += 1
                    pbar2 = (afs[a] + afs[b]) / 2.0
                    ht2 = 2.0 * pbar2 * (1.0 - pbar2)
                    if ht2 <= 0.0:
                        continue
                    hs2 = (2.0 * afs[a] * (1.0 - afs[a]) +
                           2.0 * afs[b] * (1.0 - afs[b])) / 2.0
                    acc_ht[k] += ht2
                    acc_hs[k] += hs2
        n_used += 1

    p_query.stdout.close()
    p_view.wait()
    p_query.wait()
    msg = "chr" + chrom + ": used " + str(n_used) + " CDS SNVs"
    print(msg)
    return n_used


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chroms", nargs="+", required=True)
    ap.add_argument("--shared", default=DEFAULT_SHARED)
    ap.add_argument("--annotation", default=DEFAULT_ANN)
    ap.add_argument("--gtf", default=None)
    ap.add_argument("--mask", default=None,
                    help="accessibility mask (BED); gene-level filter "
                         "(>= --min-accessible of CDS in mask, as task 2)")
    ap.add_argument("--min-accessible", type=float, default=0.5)
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    out_dir = args.outdir or os.path.join(
        os.path.dirname(os.path.abspath(args.annotation)), "task3")
    os.makedirs(out_dir, exist_ok=True)

    mask = load_mask(args.mask) if args.mask else None
    canonical_by_gene, gene_to_fam, families = load_annotation(args.annotation)
    gtf = args.gtf or find_gtf(args.shared)
    print("GTF: " + gtf)
    intervals, starts = load_cds(gtf, gene_to_fam, families,
                                 canonical_by_gene, mask,
                                 args.min_accessible)

    # fam_hs[fam][0] = overall; fam_hs[fam][1..10] = pairwise
    fam_hs = defaultdict(lambda: [0.0] * (len(PAIRS) + 1))
    fam_ht = defaultdict(lambda: [0.0] * (len(PAIRS) + 1))
    fam_snv = defaultdict(int)

    for chrom in args.chroms:
        process_chromosome(chrom, args.shared, intervals, starts,
                           fam_hs, fam_ht, fam_snv)

    out_path = os.path.join(out_dir, "family_fst.tsv")
    header = (["family_id", "family_name", "n_genes", "n_snvs", "cds_kb",
               "fst"] +
              ["fst_" + a + "_" + b for (a, b) in PAIRS])
    rows = []
    for fam in fam_snv:
        info = families[fam]
        kb = info["cds_bp"] / 1000.0
        hs_all, ht_all = fam_hs[fam][0], fam_ht[fam][0]
        fst_all = (1.0 - hs_all / ht_all) if ht_all > 0 else None
        row = {
            "family_id": fam,
            "family_name": info["name"],
            "n_genes": str(len(info["genes"])),
            "n_snvs": str(fam_snv[fam]),
            "cds_kb": str(round(kb, 3)),
            "fst": "NA" if fst_all is None else str(round(fst_all, 6)),
        }
        for k, (a, b) in enumerate(PAIRS):
            hs, ht = fam_hs[fam][k + 1], fam_ht[fam][k + 1]
            row["fst_" + a + "_" + b] = ("NA" if ht <= 0 else
                                         str(round(1.0 - hs / ht, 6)))
        rows.append(row)
    rows.sort(key=lambda r: (-1.0 if r["fst"] == "NA" else float(r["fst"])),
              reverse=True)
    with open(out_path, "w") as fh:
        fh.write(TAB.join(header) + NL)
        for r in rows:
            fh.write(TAB.join(r[h] for h in header) + NL)
    print("Table: " + out_path + " (" + str(len(rows)) + " families)")

    print()
    print("Top 10 families by Fst (5 populations combined):")
    shown = 0
    for r in rows:
        if r["fst"] == "NA":
            break
        print("  " + r["family_id"] + " " + r["family_name"] +
              "  fst=" + r["fst"] + "  snvs=" + r["n_snvs"])
        shown += 1
        if shown >= 10:
            break


if __name__ == "__main__":
    main()
