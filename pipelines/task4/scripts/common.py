"""Small helpers shared by the task4 scripts. Intervals are 0-based and half-open, like BED."""
import numpy as np
import pandas as pd

AUTOSOMES = [f"chr{n}" for n in range(1, 23)]
METRICS = ["snv_per_kb", "pi"]


def read_tsv(path, **options):
    return pd.read_csv(path, sep="\t", **options)


def write_tsv(table, path):
    table.to_csv(path, sep="\t", index=False, na_rep="NA", lineterminator="\n")


def ranks(values):
    """Rank 1 = highest; ties share the average rank."""
    return values.rank(ascending=False, method="average")


def read_snvs(folder, chromosome):
    """Biallelic SNVs of mini-task 1, pooled over all 500 people."""
    return read_tsv(f"{folder}/{chromosome}.snv.tsv.gz", header=None, usecols=range(6),
                    names=["chrom", "pos", "ref", "alt", "ac", "an"]).sort_values("pos", ignore_index=True)


def merge_intervals(intervals):
    merged = []
    for start, end in intervals[np.argsort(intervals[:, 0], kind="stable")]:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return np.array(merged, dtype=np.int64).reshape(-1, 2)


def intersect(intervals, mask):
    """Parts of each interval inside the mask, and the row of the interval each part came from."""
    first = np.searchsorted(mask[:, 1], intervals[:, 0], side="right")
    count = np.searchsorted(mask[:, 0], intervals[:, 1], side="left") - first
    row = np.repeat(np.arange(len(intervals)), count)
    mask_row = np.arange(count.sum()) + np.repeat(first - (np.cumsum(count) - count), count)
    return row, np.column_stack([np.maximum(intervals[row, 0], mask[mask_row, 0]),
                                 np.minimum(intervals[row, 1], mask[mask_row, 1])])


def inside(positions, regions):
    """Which 0-based positions lie in the sorted, non-overlapping regions."""
    last = np.searchsorted(regions[:, 0], positions, side="right") - 1
    return (last >= 0) & (positions < regions[np.maximum(last, 0), 1])


def sum_in(positions, values, starts, ends):
    """Sum of the values whose (sorted) position lies in each interval."""
    values = np.asarray(values)
    total = np.concatenate([np.zeros((1, *values.shape[1:]), values.dtype), np.cumsum(values, axis=0)])
    return total[np.searchsorted(positions, ends)] - total[np.searchsorted(positions, starts)]
