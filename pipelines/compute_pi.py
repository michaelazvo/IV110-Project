#!/usr/bin/env python3
# compute_pi.py (v5) - Task 3: nucleotide diversity (pi) per gene family
# per population, on the coding sequence (CDS of the canonical transcript).
#
# Changes in v5 (mask harmonization with task 2):
#   1) the mask is applied at the GENE level, not per position (as in
#      task 2): a gene is used only if at least --min-accessible
#      (default 0.5) of its canonical CDS lies inside the mask;
#      SNVs are not position-filtered
#   2) after the gene filter only families with >= 3 usable genes are kept
#
# Changes in v4 (presentation consistency):
#   1) CDS of the canonical transcript only (IDs compared without the
#      version suffix, because the annotation table and the GENCODE GTF
#      use different ID formats); a gene without its canonical CDS in
#      the GTF falls back to the merged CDS of all its transcripts
#      (fallback, counted and reported)
#   2) optional accessibility mask (1000G strict, GRCh38) via --mask
#   3) a variant fixed in some population (AF=0 or 1) is no longer
#      dropped: it contributes zero pi to that population (2p(1-p)=0)
#
# Inputs (team pipeline dusky_v/iv110-shared):
#   - GENCODE v50 GTF (gtf or gtf.gz) - searched automatically in --shared
#   - master_annotation_table_extended.tsv (contains canonical_transcript_id,
#     family_id, filters)
#   - VCF of 500 individuals with INFO fields AF_AFR, AF_AMR, AF_EAS,
#     AF_EUR, AF_SAS
#
# Computation:
#   - gene filters: protein_coding, mapping_status=matched,
#     family_size>=3, n_fraction_gene<0.05 (team filters)
#   - biallelic SNVs only (bcftools view -m2 -M2 -v snps)
#   - SNVs inside CDS blocks of the canonical transcript only
#   - pi per site per population: 2*p*(1-p) * n/(n-1),  n = 200 alleles
#   - family: sum of pi over its CDS blocks, normalized per kb of CDS
#
# Run on skirit:
#   module load bcftools py-matplotlib
#   python3 compute_pi.py --chroms 22
#   python3 compute_pi.py --chroms 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22
#
# Compatible with Python 3.7. No escape sequences.

import argparse
import csv
import glob
import gzip
import os
import re
import subprocess
import sys
from bisect import bisect_right
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

TAB = chr(9)
NL = chr(10)

DEFAULT_SHARED = "/storage/brno2/home/dusky_v/iv110-shared"
DEFAULT_ANN = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "results",
    "master_annotation_table_extended.tsv")

POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
N_ALLELES = 200
MAX_CDS_OVERLAP = 100000  # max backward step when looking for overlapping CDS blocks

COLORS = {"AFR": "#0279EE", "AMR": "#FF9400", "EAS": "#75A025",
          "EUR": "#E9ED4C", "SAS": "#FD9BED"}

ATTR_RE = re.compile('(\S+) "([^"]*)"')


def die(msg):
    print("ERROR: " + msg)
    sys.exit(1)


def norm_chrom(c):
    c = str(c).strip()
    return c[3:] if c.startswith("chr") else c


# ------------------------------------------------------------------
# 1) annotation table -> gene filters + canonical transcripts + families
# ------------------------------------------------------------------

def load_annotation(path):
    """Return (canonical_by_gene, gene_to_fam, families).

    canonical_by_gene: gene_id_base -> canonical_transcript_id
    gene_to_fam: gene_id_base -> family_id
    families: family_id -> {"name":..., "genes": set()}
    Family CDS lengths are computed later from the GTF (load_cds).
    """
    if not os.path.isfile(path):
        die("Annotation table not found: " + path)
    canonical_by_gene = {}
    gene_to_fam = {}
    families = {}
    n_kept = 0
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
            gname = (row.get("gene_name") or "").strip()
            if fam not in families:
                families[fam] = {"name": (row.get("family_name") or "").strip(),
                                 "genes": set(), "cds_bp": 0}
            if gene_id not in families[fam]["genes"]:
                families[fam]["genes"].add(gene_id)
                canonical_by_gene[gene_id] = tx
                gene_to_fam[gene_id] = fam
                n_kept += 1
    if not canonical_by_gene:
        die("No gene left after the filters. Check the annotation table: " + path)
    print("Annotation: " + str(n_kept) + " genes in " + str(len(families)) +
          " families after filters")
    return canonical_by_gene, gene_to_fam, families


# ------------------------------------------------------------------
# 2) GENCODE GTF -> CDS blocks of canonical transcripts
# ------------------------------------------------------------------

def find_gtf(shared):
    hits = []
    for pattern in ["data/annotations/*.gtf*", "data/*/*.gtf*", "data/*.gtf*",
                    "*.gtf*"]:
        for p in sorted(glob.glob(os.path.join(shared, pattern))):
            base = os.path.basename(p).lower()
            if "gencode" in base and p not in hits:
                hits.append(p)
    if len(hits) == 0:
        die("GENCODE GTF not found in " + shared +
            " - pass it via the --gtf argument")
    if len(hits) > 1:
        print("Found several GTF files:")
        for h in hits:
            print("  " + h)
        print("Using the first one: " + hits[0] + " (adjust --gtf if needed)")
    return hits[0]


def load_cds(gtf_path, gene_to_fam, families, canonical_by_gene,
             mask=None, min_accessible=0.5):
    """Take the CDS blocks of canonical transcripts of the filtered genes
    from the GTF.

    Canonical transcript_ids are compared without the version suffix
    (GENCODE has "ENST123.11", the annotation table may have "ENST123"
    or "ENST123.11"). A gene whose canonical transcript is not in the
    GTF falls back to the merged CDS of all its transcripts (fallback;
    counted and reported).

    If a mask is given, the GENE-level filter of task 2 applies:
    a gene is used only if >= min_accessible of its CDS lies in the
    mask; afterwards only families with >= 3 usable genes are kept.

    Returns (intervals, starts):
      intervals: chrom -> sorted [(start0, end, family_id)]  (0-based,
      merged)
      families[fam]["cds_bp"] = family CDS length (without duplicates)
    """
    canon_set = set(tx.split(".")[0] for tx in canonical_by_gene.values())
    opener = gzip.open if gtf_path.endswith(".gz") else open
    canon_ivs = defaultdict(list)   # (gene_id, chrom) -> [(start0, end)]
    all_ivs = defaultdict(list)     # (gene_id, chrom) -> [(start0, end)]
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
        die("No CDS blocks left from the GTF (" + gtf_path + "). "
            "Usually the gene_id format differs between the GTF and "
            "the annotation table. Send me this output: zcat " +
            gtf_path +
            " | awk -F[tab] '$3==\"CDS\"' | head -2")
    n_canon = sum(1 for key in all_ivs if canon_ivs.get(key))
    n_fallback = len(all_ivs) - n_canon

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

    # --- gene-level mask filter (task 2 rule) -----------------------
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

    # --- merge into family CDS blocks ----------------------------------
    blocks = defaultdict(list)   # (chrom, fam) -> [(start0, end)]
    for (gid, chrom), ivs in gene_blocks.items():
        blocks[(chrom, gene_to_fam[gid])].extend(ivs)
    intervals = defaultdict(list)
    for (chrom, fam), ivs in blocks.items():
        ivs.sort()
        merged_s, merged_e = ivs[0]
        for s, e in ivs[1:]:
            if s <= merged_e:                      # prekryv -> sloucit
                merged_e = max(merged_e, e)
            else:
                intervals[chrom].append((merged_s, merged_e, fam))
                families[fam]["cds_bp"] += merged_e - merged_s
                merged_s, merged_e = s, e
        intervals[chrom].append((merged_s, merged_e, fam))
        families[fam]["cds_bp"] += merged_e - merged_s
    n_blocks = sum(len(v) for v in intervals.values())
    starts = {}
    for chrom, ivs in intervals.items():
        ivs.sort(key=lambda x: x[0])
        starts[chrom] = [iv[0] for iv in ivs]
    print("GTF: " + str(n_lines) + " CDS lines -> " + str(n_blocks) +
          " merged CDS blocks")
    print("Canonical transcript found for " + str(n_canon) +
          " genes; fallback (merged CDS of all transcripts) for " +
          str(n_fallback) + " genes")
    return intervals, starts


# ------------------------------------------------------------------
# 3) accessibility mask (1000G strict, GRCh38, BED 0-based)
# ------------------------------------------------------------------

def load_mask(path):
    """Read the mask BED (chrom, start, end; 0-based, end exclusive).

    Returns dict chrom -> (starts, ends) - sorted, non-overlapping.
    """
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
    print("Mask: " + path)
    print("  " + str(len(out)) + " chromosomes, " +
          str(sum(len(v[0]) for v in out.values())) + " intervals")
    return out


def in_mask(mask_chrom, pos0):
    """Is the (0-based) position inside the mask? (sorted non-overlapping)"""
    starts, ends = mask_chrom
    idx = bisect_right(starts, pos0) - 1
    return idx >= 0 and ends[idx] > pos0


# ------------------------------------------------------------------
# 4) VCF stream -> pi per site per population -> accumulate per family
# ------------------------------------------------------------------

def vcf_path(shared, chrom):
    return os.path.join(shared, "data", "processed", "500samples",
                        "chr" + chrom + "_500samples.vcf.gz")


def process_chromosome(chrom, shared, intervals, starts, fam_pi, fam_snv):
    path = vcf_path(shared, chrom)
    if not os.path.isfile(path):
        print("WARNING: not found " + path + " - skipping")
        return 0
    fmt = TAB.join(["%CHROM", "%POS"] +
                   ["%AF_" + p for p in POPS]) + NL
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
    correction = N_ALLELES / float(N_ALLELES - 1)

    for raw in p_query.stdout:
        f = raw.rstrip(NL).split(TAB)
        if len(f) != len(POPS) + 2:
            continue
        try:
            pos = int(f[1])   # 1-based (VCF)
        except ValueError:
            continue
        afs = []
        ok = True
        for v in f[2:]:
            try:
                p = float(v)
            except ValueError:
                ok = False   # missing value (".") -> skip the variant
                break
            # p = 0 or 1 is fine: 2p(1-p) = 0, contributes zero
            # (dropping them would unfairly remove population-specific variants)
            afs.append(p)
        if not ok:
            continue
        # CDS blocks containing this position (pos 1-based; block [s0, e))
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
            acc = fam_pi[fam]
            for i, p in enumerate(afs):
                acc[i] += 2.0 * p * (1.0 - p) * correction
            fam_snv[fam] += 1
        n_used += 1

    p_query.stdout.close()
    rc_view = p_view.wait()
    rc_query = p_query.wait()
    if rc_view != 0 or rc_query != 0:
        print("WARNING: bcftools exited with code " + str(rc_view) + "/" +
              str(rc_query) + " on chr" + chrom)
    msg = "chr" + chrom + ": used " + str(n_used) + " CDS SNVs"
    print(msg)
    return n_used


# ------------------------------------------------------------------
# 4) result table
# ------------------------------------------------------------------

def write_table(families, fam_pi, fam_snv, out_path):
    rows = []
    for fam, acc in fam_pi.items():
        snvs = fam_snv[fam]
        info = families[fam]
        kb = info["cds_bp"] / 1000.0
        if kb <= 0:
            continue
        pi_norm = [a / kb for a in acc]
        lo, hi = min(pi_norm), max(pi_norm)
        rows.append({
            "family_id": fam,
            "family_name": info["name"],
            "n_genes": str(len(info["genes"])),
            "n_snvs": str(snvs),
            "low_nsnv": "yes" if snvs < 10 else "no",
            "cds_kb": str(round(kb, 3)),
            "pi_AFR": str(round(pi_norm[0], 6)),
            "pi_AMR": str(round(pi_norm[1], 6)),
            "pi_EAS": str(round(pi_norm[2], 6)),
            "pi_EUR": str(round(pi_norm[3], 6)),
            "pi_SAS": str(round(pi_norm[4], 6)),
            "pi_mean": str(round(sum(pi_norm) / len(pi_norm), 6)),
            "pi_range": str(round(hi - lo, 6)),
        })
    for r in rows:
        vals = [float(r["pi_" + p]) for p in POPS]
        if min(vals) > 0:
            r["pi_ratio"] = str(round(max(vals) / min(vals), 3))
        else:
            r["pi_ratio"] = "NA"
    rows.sort(key=lambda r: float(r["pi_range"]), reverse=True)

    header = ["family_id", "family_name", "n_genes", "n_snvs", "low_nsnv",
              "cds_kb", "pi_AFR", "pi_AMR", "pi_EAS", "pi_EUR", "pi_SAS",
              "pi_mean", "pi_range", "pi_ratio"]
    with open(out_path, "w") as fh:
        fh.write(TAB.join(header) + NL)
        for r in rows:
            fh.write(TAB.join(r[h] for h in header) + NL)
    print("Table: " + out_path + " (" + str(len(rows)) + " families)")
    return rows


# ------------------------------------------------------------------
# 5) figures
# ------------------------------------------------------------------

def plot_all(rows, out_dir):
    nonzero = [float(r["pi_" + p]) for r in rows for p in POPS
               if float(r["pi_" + p]) > 0]
    eps = (min(nonzero) / 2.0) if nonzero else 1e-9

    def ratio_of(r):
        v = [float(r["pi_" + p]) for p in POPS]
        lo = min(v)
        return (max(v) / lo) if lo > 0 else (max(v) / eps)

    ranked = sorted(rows, key=ratio_of, reverse=True)

    # 1) heatmap: top 30 families, z-score per family
    top = ranked[:30]
    mat = np.array([[float(r["pi_" + p]) for p in POPS] for r in top])
    zs = (mat - mat.mean(axis=1, keepdims=True)) / \
        (mat.std(axis=1, keepdims=True) + 1e-12)
    labels = [r["family_name"][:28] or r["family_id"] for r in top]
    fig, ax = plt.subplots(figsize=(7, 10))
    im = ax.imshow(zs, aspect="auto", cmap="RdYlBu_r")
    ax.set_xticks(range(len(POPS)))
    ax.set_xticklabels(POPS)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(labels, fontsize=7)
    fig.colorbar(im, ax=ax, label="pi z-score (per family)")
    ax.set_title("Nucleotide diversity: most differentiated families")
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "pi_heatmap.png"), dpi=150)
    plt.close(fig)

    # 2) ranking: top 15 by the max/min ratio
    t15 = ranked[:15][::-1]
    names = [r["family_name"][:34] or r["family_id"] for r in t15]
    vals = [ratio_of(r) for r in t15]
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.barh(names, vals, color="#0279EE")
    ax.set_xlabel("pi ratio (max / min across populations)")
    ax.set_title("Top 15 most differentiated gene families")
    ax.tick_params(axis="y", labelsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "pi_ranking.png"), dpi=150)
    plt.close(fig)

    # 3) pi distribution per population
    fig, ax = plt.subplots(figsize=(8, 5))
    for p in POPS:
        vals = [float(r["pi_" + p]) for r in rows if float(r["pi_" + p]) > 0]
        if not vals:
            continue
        hist, edges = np.histogram(vals, bins=60, density=True)
        centers = (edges[:-1] + edges[1:]) / 2.0
        ax.plot(centers, hist, color=COLORS[p], label=p, linewidth=1.6)
    ax.set_xlabel("pi per gene family (per kb of CDS)")
    ax.set_ylabel("Density")
    ax.set_title("Distribution of family diversity per population")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "pi_distributions.png"), dpi=150)
    plt.close(fig)

    # 4) scatter of the two most contrasted populations
    med = {p: np.median([float(r["pi_" + p]) for r in rows
                         if float(r["pi_" + p]) > 0] or [0]) for p in POPS}
    pair = max(((a, b) for i, a in enumerate(POPS) for b in POPS[i + 1:]),
               key=lambda ab: max(med[ab[0]], med[ab[1]]) /
               max(min(med[ab[0]], med[ab[1]]), 1e-12))
    xvals = [float(r["pi_" + pair[0]]) for r in rows]
    yvals = [float(r["pi_" + pair[1]]) for r in rows]
    fig, ax = plt.subplots(figsize=(6.5, 6.5))
    ax.scatter(xvals, yvals, s=8, alpha=0.4, color="#0279EE",
               edgecolors="none")
    m = max(max(xvals), max(yvals)) or 1.0
    ax.plot([0, m], [0, m], color="grey", linewidth=0.8, linestyle="--")
    for r in ranked[:5]:
        ax.annotate(r["family_name"][:20] or r["family_id"],
                    (float(r["pi_" + pair[0]]), float(r["pi_" + pair[1]])),
                    fontsize=7)
    ax.set_xlabel("pi per family, " + pair[0])
    ax.set_ylabel("pi per family, " + pair[1])
    ax.set_title("Family diversity: " + pair[0] + " vs " + pair[1])
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "pi_scatter.png"), dpi=150)
    plt.close(fig)

    print("Figures saved to " + out_dir)


# ------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chroms", nargs="+", required=True,
                    help="chromosome numbers, e.g.: 22  or  1 2 ... 22")
    ap.add_argument("--shared", default=DEFAULT_SHARED)
    ap.add_argument("--annotation", default=DEFAULT_ANN)
    ap.add_argument("--gtf", default=None,
                    help="path to the GENCODE GTF; otherwise auto-search in --shared")
    ap.add_argument("--mask", default=None,
                    help="accessibility mask (BED, 1000G strict GRCh38); "
                         "gene-level filter: a gene is used only with >= "
                         "--min-accessible of CDS in the mask (as task 2)")
    ap.add_argument("--min-accessible", type=float, default=0.5,
                    help="min. share of gene CDS inside the mask (default 0.5)")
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

    fam_pi = defaultdict(lambda: [0.0] * len(POPS))
    fam_snv = defaultdict(int)

    for chrom in args.chroms:
        process_chromosome(chrom, args.shared, intervals, starts,
                           fam_pi, fam_snv)

    out_table = os.path.join(out_dir, "family_pi.tsv")
    rows = write_table(families, fam_pi, fam_snv, out_table)

    if rows:
        plot_all(rows, out_dir)
        top3 = rows[:3]
        print()
        print("Top 3 most differentiated families (by pi_range):")
        for r in top3:
            print("  " + r["family_id"] + " " + r["family_name"] +
                  "  range=" + r["pi_range"] + "  ratio=" + r["pi_ratio"] +
                  "  snvs=" + r["n_snvs"])
    else:
        print("WARNING: no family got any SNV - the table is empty.")


if __name__ == "__main__":
    main()
