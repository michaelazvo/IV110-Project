"""Step 3: segregating SNVs per kb of accessible CDS in windows along the genome.

Every base and SNV counts once, even where genes overlap. Also writes the BED file of the accessible CDS,
which is used to extract the population counts from the VCFs.
"""
import argparse
from pathlib import Path
import re

import numpy as np
import pandas as pd

from common import AUTOSOMES, inside, intersect, merge_intervals, read_snvs, read_tsv, write_tsv


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("accessible-cds", "variants-dir", "task2-logs", "out", "bed"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--window-mb", type=int, nargs="+", default=[5, 10])
    parser.add_argument("--min-bp", type=int, default=10_000, help="rank only windows with at least this much accessible CDS")
    args = parser.parse_args()

    cds = read_tsv(args.accessible_cds)
    tables, regions = [], []
    for chromosome in AUTOSOMES:
        length = int(re.search(r"sequence length: (\d+)", (args.task2_logs / f"{chromosome}.log").read_text())[1])
        pieces = cds[cds.chromosome.eq(chromosome)]
        region = merge_intervals(pieces[["start", "end"]].to_numpy())
        regions.append(pd.DataFrame(region).assign(chromosome=chromosome)[["chromosome", 0, 1]])
        snvs = read_snvs(args.variants_dir, chromosome)
        pos = snvs.pos[snvs.ac.gt(0) & snvs.ac.lt(snvs.an)].to_numpy() - 1
        pos = pos[inside(pos, region)]
        for width in (mb * 1_000_000 for mb in args.window_mb):
            edges = np.append(np.arange(0, length, width), length)
            windows = np.column_stack([edges[:-1], edges[1:]])
            row, part = intersect(windows, region)
            by_gene = pd.DataFrame({"window": pieces.start // width, "gene": pieces.gene_id})
            by_gene = pd.concat([by_gene, by_gene.assign(window=(pieces.end - 1) // width)]).drop_duplicates()
            tables.append(pd.DataFrame({
                "window_mb": width // 1_000_000, "chromosome": chromosome, "start": edges[:-1], "end": edges[1:],
                "genes": np.bincount(by_gene.window, minlength=len(windows)),
                "accessible_bp": np.bincount(row, part[:, 1] - part[:, 0], minlength=len(windows)).astype(int),
                "segregating_snvs": np.bincount(pos // width, minlength=len(windows))}))
    windows = pd.concat(tables).sort_values("window_mb", kind="stable")
    windows["snv_per_kb"] = 1000 * windows.segregating_snvs / windows.accessible_bp.where(windows.accessible_bp.gt(0))
    ranked = windows.snv_per_kb.where(windows.accessible_bp.ge(args.min_bp))
    windows["rank"] = ranked.groupby(windows.window_mb).rank(ascending=False)
    write_tsv(windows, args.out)
    regions = pd.concat(regions)
    regions.to_csv(args.bed, sep="\t", header=False, index=False, lineterminator="\n")

    one_width = windows[windows.window_mb.eq(args.window_mb[0])]
    print(f"{one_width.segregating_snvs.sum():,} segregating SNVs in {one_width.accessible_bp.sum():,} accessible CDS bases")
    for width, table in windows.groupby("window_mb"):
        top = table.loc[table["rank"].eq(1)].iloc[0]
        print(f"densest {width} Mb window: {top.chromosome}:{top.start:,}-{top.end:,} with {top.snv_per_kb:.2f} SNVs per kb")


if __name__ == "__main__":
    main()
