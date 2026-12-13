#!/usr/bin/env python3
"""STEP 6 - sanity checks against published values for the 1000 Genomes data and against the other mini-tasks.
Prints a table: our value | what to expect | source. Nothing here changes the results."""
import argparse, glob, os
import numpy as np, pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-alleles", type=int, default=1000)
    ap.add_argument("--compare", default="", help="another OUT directory (e.g. the run without the mask)")
    a = ap.parse_args()
    R = os.path.join(a.outdir, "results")
    sfs = pd.read_csv(f"{R}/sfs.tsv", sep="\t"); fam = pd.read_csv(f"{R}/family_summary.tsv", sep="\t")
    ts = tv = 0
    for f in glob.glob(f"{a.outdir}/variants/chr*.snv.tsv.gz"):
        v = pd.read_csv(f, sep="\t", header=None, usecols=[2, 3], names=["ref", "alt"])
        r, t = v.ref.to_numpy(), v.alt.to_numpy()
        is_ts = ((r == "A") & (t == "G")) | ((r == "G") & (t == "A")) | ((r == "C") & (t == "T")) | ((r == "T") & (t == "C"))
        ts += int(is_ts.sum()); tv += int((~is_ts).sum())
    tot = sfs.n_cds.sum()
    single = float(sfs.loc[sfs.mac == 1, "n_cds"].sum()) / tot
    rare = float(sfs.loc[sfs.mac < 0.01 * a.n_alleles, "n_cds"].sum()) / tot
    a_n = sum(1.0 / i for i in range(1, a.n_alleles))
    rows = [
     ("SNVs in CDS", f"{int(tot):,}", "-", "-"),
     ("Ts/Tv of CDS SNVs", f"{ts / max(tv, 1):.2f}", "about 3.0 (human exomes; genome-wide 2.0-2.1)", "Bainbridge 2011, cited in Guo et al. 2014 (PMC4308666)"),
     ("share of singletons (AC = 1)", f"{single:.1%}", "47.6 % in the 3,202-sample cohort (all variants, genome-wide); fewer with 500 people", "Byrska-Bishop et al. 2022, Cell"),
     ("share of rare (MAF < 1 %)", f"{rare:.1%}", "85.1 % (47.6 % + 37.5 %) in the 3,202-sample cohort; lower with 500 people", "Byrska-Bishop et al. 2022, Cell"),
     ("median theta_W per kb (families)", f"{fam.theta_w_per_kb.median():.2f}", "1.2 in mini-task 2 (Michaela, median over her families)", "team"),
     ("median pi per kb (families)", f"{fam.pi_per_kb.median():.2f}", "0.4 in mini-task 2 (Michaela, median over her families)", "team"),
     ("families / genes", f"{len(fam):,} / {int(fam.n_genes.sum()):,}", "1,512 (mini-task 2), 1,659 (mini-task 3)", "team"),
    ]
    w = max(len(r[0]) for r in rows)
    for r in rows:
        print(f"{r[0]:{w}s} | ours: {r[1]:>14s} | expected: {r[2]} | {r[3]}")
    if a.compare:
        o = pd.read_csv(os.path.join(a.compare, "results", "family_summary.tsv"), sep="\t")
        m = fam.merge(o, on="family_id", suffixes=("", "_o"))
        rho = m.snv_per_kb.rank().corr(m.snv_per_kb_o.rank())
        print(f"\ncompare with {a.compare}: {len(m)} common families, Spearman rho of density = {rho:.3f}; "
              f"median density {fam.snv_per_kb.median():.2f} vs {o.snv_per_kb.median():.2f}")


if __name__ == "__main__":
    main()
