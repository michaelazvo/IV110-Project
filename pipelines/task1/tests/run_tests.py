#!/usr/bin/env python3
"""Self-contained tests of the task-1 pipeline on SYNTHETIC data (no cluster, no real data needed).
Run:  python3 tests/run_tests.py
Each check compares the pipeline with an independent brute-force or analytical calculation."""
import gzip, os, re, shutil, subprocess, sys, tempfile
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); S = os.path.join(os.path.dirname(HERE), "scripts")
PY = sys.executable; RES = []


def check(name, ok, detail=""):
    RES.append(bool(ok)); print(("PASS  " if ok else "FAIL  ") + name + (f"   [{detail}]" if detail and not ok else ""))


def run(*args):
    return subprocess.run([PY] + [str(a) for a in args], capture_output=True, text=True, check=True).stdout


def annot_row(i, ch, st, ln, fam, cl):
    return dict(gene_id=f"ENSG{i:011d}.5", gene_id_base=f"ENSG{i:011d}", gene_name=f"G{i}", chromosome=f"chr{ch}", start=st, end=st + ln, strand="+",
                gene_type="protein_coding", family_id=fam, family_name=f"Fam {fam}", mapping_status="matched", family_size=5, gene_length=ln + 1,
                canonical_transcript_id=f"ENST{i:011d}.2", cds_length=cl, gc_gene=.4, gc_cds=.5, n_fraction_gene=0.0)


def write_gtf(path, lines):
    with gzip.open(path, "wt") as f:
        f.writelines(lines)


def cds_line(ch, s, e, i):
    return f'chr{ch}\tH\tCDS\t{s}\t{e}\t.\t+\t0\tgene_id "x"; transcript_id "ENST{i:011d}.2";\n'


def pipeline(tmp, annot, gtf, variants_dir, chroms, extra01=()):
    G, R = f"{tmp}/genes", f"{tmp}/results"; os.makedirs(G, exist_ok=True); os.makedirs(R, exist_ok=True)
    run(f"{S}/01_prepare_genes.py", "--annotation", annot, "--gtf", gtf, "--outdir", G, *extra01)
    run(f"{S}/03_count_variants.py", "--genes", f"{G}/selected_genes.tsv", "--cds", f"{G}/cds_intervals.tsv", "--variants-dir", variants_dir, "--outdir", R, "--chroms", *chroms)
    run(f"{S}/04_family_summary.py", "--gene-counts", f"{R}/gene_counts.tsv", "--out", f"{R}/family_summary.tsv", "--n-alleles", "1000")


# ---------------------------------------------------------------- test 1: tiny analytical dataset
def test_analytical():
    tmp = tempfile.mkdtemp(); acs = [1, 9, 10, 49, 50, 500]
    rows, gtf, var = [], [], []
    for k in range(3):                                   # one family of 3 genes, CDS = 1000 bp each
        st = 10000 * (k + 1); rows.append(annot_row(k, 21, st, 2000, "PTHR00001", 1000)); gtf.append(cds_line(21, st, st + 999, k))
        for j, ac in enumerate(acs):
            alt = "G" if j < 4 else "C"                  # 4 transitions (A>G) and 2 transversions (A>C) per gene
            var.append(("chr21", st + 10 * j + 5, "A", alt, ac, 1000, min(ac, 1000 - ac) / 1000))
    pd.DataFrame(rows).to_csv(f"{tmp}/annot.tsv", sep="\t", index=False); write_gtf(f"{tmp}/g.gtf.gz", gtf)
    os.makedirs(f"{tmp}/variants"); pd.DataFrame(var).to_csv(f"{tmp}/variants/chr21.snv.tsv.gz", sep="\t", header=False, index=False)
    pipeline(tmp, f"{tmp}/annot.tsv", f"{tmp}/g.gtf.gz", f"{tmp}/variants", ["21"])
    f = pd.read_csv(f"{tmp}/results/family_summary.tsv", sep="\t").iloc[0]
    check("family has 3 genes and 3.0 kb of CDS", f.n_genes == 3 and abs(f.total_cds_kb - 3.0) < 1e-9)
    check("18 SNVs counted", f.snv == 18)
    check("MAF classes at the boundaries (AC 9 rare, 10 low, 49 low, 50 common)", (f.rare, f.low, f.common) == (6, 6, 6), f"{(f.rare, f.low, f.common)}")
    check("density = 18 SNVs / 3 kb = 6.0", abs(f.snv_per_kb - 6.0) < 1e-9)
    n = 1000; het = sum(2 * (a / n) * (1 - a / n) * n / (n - 1) for a in acs) * 3; a_n = sum(1 / i for i in range(1, n))
    check("pi per kb equals the analytical value", abs(f.pi_per_kb - het / 3.0) < 1e-9, f"{f.pi_per_kb} vs {het / 3.0}")
    check("theta_W per kb equals S / a_n / kb", abs(f.theta_w_per_kb - (18 / 3.0) / a_n) < 1e-9)
    check("singleton / rare bins sum to the SNV count", sum(f[f"bin{i}"] for i in range(10)) == 18)
    os.makedirs(f"{tmp}/outdir"); os.system(f"cp -r {tmp}/results {tmp}/outdir/results; cp -r {tmp}/variants {tmp}/outdir/variants")
    out = run(f"{S}/06_qc_literature.py", "--outdir", f"{tmp}/outdir")
    m = re.search(r"Ts/Tv of CDS SNVs\s*\| ours:\s*([0-9.]+)", out)
    check("Ts/Tv: 12 transitions / 6 transversions = 2.00", m and abs(float(m.group(1)) - 2.0) < 1e-9, out[:200])


# ---------------------------------------------------------------- test 2: random dataset, counting, mask, gene lists, offline = online
def test_random():
    tmp = tempfile.mkdtemp(); rng = np.random.default_rng(7); rows, gtf, exons = [], [], {}
    for i in range(240):
        ch = int(rng.choice([21, 22])); st = int(rng.integers(2e5, 3e6)); ln = int(rng.integers(8e3, 8e4)); en = st + ln
        e1 = (st + 100, st + 400); e2 = (en - 600, en - 200); fam = f"PTHR{i % 48:05d}"
        rows.append(annot_row(i, ch, st, ln, fam, (e1[1] - e1[0] + 1) + (e2[1] - e2[0] + 1)))
        for e in (e1, e2): gtf.append(cds_line(ch, e[0], e[1], i))
        exons[f"ENSG{i:011d}.5"] = (f"chr{ch}", [e1, e2])
    pd.DataFrame(rows).to_csv(f"{tmp}/annot.tsv", sep="\t", index=False); write_gtf(f"{tmp}/g.gtf.gz", gtf)
    os.makedirs(f"{tmp}/variants"); allv = {}
    for ch in (21, 22):
        n = 60000; pos = np.sort(rng.integers(1.5e5, 3.3e6, n)); ac = np.clip((1000 * rng.beta(.2, 2, n)).astype(int), 1, 999)
        ref = rng.choice(list("ACGT"), n); alt = np.array([rng.choice([b for b in "ACGT" if b != r]) for r in ref])
        df = pd.DataFrame(dict(c=f"chr{ch}", p=pos, r=ref, a=alt, ac=ac, an=1000, m=np.minimum(ac, 1000 - ac) / 1000)); allv[f"chr{ch}"] = df
        df.to_csv(f"{tmp}/variants/chr{ch}.snv.tsv.gz", sep="\t", header=False, index=False)
    with open(f"{tmp}/mask.bed", "w") as f:              # accessible: 100 kb out of every 125 kb
        for ch in (21, 22):
            for k in range(30): f.write(f"chr{ch}\t{k * 125000}\t{k * 125000 + 100000}\n")
    # --- no mask: brute-force comparison of per-gene counts
    A = f"{tmp}/plain"; pipeline(A, f"{tmp}/annot.tsv", f"{tmp}/g.gtf.gz", f"{tmp}/variants", ["21", "22"])
    g = pd.read_csv(f"{A}/results/gene_counts.tsv", sep="\t").set_index("gene_id"); bad = 0
    for gid, r in g.sample(25, random_state=1).iterrows():
        ch, ex = exons[gid]; v = allv[ch]; sel = pd.concat([v[(v.p >= s) & (v.p <= e)] for s, e in ex])
        bad += not (r.snv == len(sel) and r.rare == (sel.m < .01).sum() and r.common == (sel.m >= .05).sum() and r.cds_len == sum(e - s + 1 for s, e in ex))
    check("per-gene SNV / rare / common counts and CDS length equal a brute-force count (25 genes)", bad == 0, f"{bad} mismatches")
    # --- mask: base-pair level brute force
    B = f"{tmp}/masked"; pipeline(B, f"{tmp}/annot.tsv", f"{tmp}/g.gtf.gz", f"{tmp}/variants", ["21", "22"], ["--mask", f"{tmp}/mask.bed", "--min-accessible", "0.5"])
    sg = pd.read_csv(f"{B}/genes/selected_genes.tsv", sep="\t").set_index("gene_id"); cm = pd.read_csv(f"{B}/genes/cds_intervals.tsv", sep="\t")
    acc = {ch: np.zeros(3_800_000, bool) for ch in ("chr21", "chr22")}
    for ch in acc:
        for k in range(30): acc[ch][k * 125000:k * 125000 + 100000] = True
    ok = True; exp_keep = set()
    for gid, (ch, ex) in exons.items():
        full = sum(e - s + 1 for s, e in ex); a = sum(acc[ch][s - 1:e].sum() for s, e in ex)
        if a / full >= 0.5: exp_keep.add(gid)
        if gid in sg.index: ok &= (sg.loc[gid, "cds_len_masked"] == a)
    check("masked CDS lengths equal a base-pair level count", ok)
    check("the 50 % rule keeps exactly the expected genes (after the family-size recheck)", set(sg.index) <= exp_keep and len(exp_keep - set(sg.index)) <= 24,
          f"{len(sg)} kept, {len(exp_keep)} pass the 50 % rule")
    check("every family has at least 3 genes after masking", (sg.groupby("family_id").size() >= 3).all())
    gm = pd.read_csv(f"{B}/results/gene_counts.tsv", sep="\t").set_index("gene_id")
    check("masked CDS length in the counts = accessible length", (gm.cds_len == sg.loc[gm.index, "cds_len_masked"]).all())
    # --- offline mask on the finished unmasked run must give the same numbers as the masked run
    C = f"{tmp}/offline"; os.makedirs(f"{A}/variants", exist_ok=True); os.system(f"cp {tmp}/variants/* {A}/variants/")
    run(f"{S}/07_mask_offline.py", "--run", A, "--mask", f"{tmp}/mask.bed", "--outdir", C)
    run(f"{S}/03_count_variants.py", "--genes", f"{C}/genes/selected_genes.tsv", "--cds", f"{C}/genes/cds_intervals.tsv", "--variants-dir", f"{C}/variants", "--outdir", f"{C}/results", "--chroms", "21", "22")
    go = pd.read_csv(f"{C}/results/gene_counts.tsv", sep="\t").set_index("gene_id")
    same = set(go.index) == set(gm.index) and all((go.loc[gm.index, c] == gm[c]).all() for c in ("snv", "rare", "low", "common", "cds_len")) \
        and abs(go.loc[gm.index, "sum_het"] - gm.sum_het).max() < 1e-9
    check("offline mask (07) gives the same counts, lengths and pi as the full run with the mask", same)
    # --- gene lists
    ids = list(exons)[:200]; open(f"{tmp}/keep.txt", "w").write("\n".join(i.split(".")[0] for i in ids))
    open(f"{tmp}/drop.txt", "w").write("\n".join(i for i in ids[:20]))
    D = f"{tmp}/lists"; pipeline(D, f"{tmp}/annot.tsv", f"{tmp}/g.gtf.gz", f"{tmp}/variants", ["21", "22"], ["--gene-list", f"{tmp}/keep.txt", "--exclude-genes", f"{tmp}/drop.txt"])
    sl = set(pd.read_csv(f"{D}/genes/selected_genes.tsv", sep="\t").gene_id)
    check("--gene-list keeps only listed genes and --exclude-genes removes listed genes", sl <= set(ids[20:]) and len(sl) > 0, f"{len(sl)} genes")
    # --- missing values are skipped
    a = pd.read_csv(f"{tmp}/annot.tsv", sep="\t", dtype=str); a.loc[:5, "family_size"] = "NA"; a.to_csv(f"{tmp}/annot_na.tsv", sep="\t", index=False, na_rep="NA")
    E = f"{tmp}/na"; os.makedirs(f"{E}/genes"); run(f"{S}/01_prepare_genes.py", "--annotation", f"{tmp}/annot_na.tsv", "--gtf", f"{tmp}/g.gtf.gz", "--outdir", f"{E}/genes")
    se = set(pd.read_csv(f"{E}/genes/selected_genes.tsv", sep="\t").gene_id)
    check("genes with missing values (NA) are skipped, not guessed", not (set(a.gene_id[:6]) & se))
    return tmp, exons, allv


# ---------------------------------------------------------------- test 3: the whole PBS script on a toy project + comparison with a task-2-like table
def test_integration(tmp, exons, allv):
    root = f"{tmp}/proj"; shutil.copytree(os.path.dirname(HERE), f"{root}/pipelines/task1", ignore=shutil.ignore_patterns("results*", "__pycache__", "tests"))
    os.makedirs(f"{root}/data/annotations"); os.makedirs(f"{root}/pipelines/task2/data"); os.makedirs(f"{root}/pipelines/task2/results"); os.makedirs(f"{root}/pipelines/task1/results/variants")
    shutil.copy(f"{tmp}/annot.tsv", f"{root}/data/annotations/master_annotation_table_extended.tsv"); shutil.copy(f"{tmp}/g.gtf.gz", f"{root}/data/annotations/gencode.v50.annotation.gtf.gz")
    shutil.copy(f"{tmp}/mask.bed", f"{root}/pipelines/task2/data/20160622.allChr.mask.bed")
    for f in os.listdir(f"{tmp}/variants"): shutil.copy(f"{tmp}/variants/{f}", f"{root}/pipelines/task1/results/variants/{f}")   # step 2 (bcftools) skips finished chromosomes
    acc = {ch: np.zeros(3_800_000, bool) for ch in ("chr21", "chr22")}
    for ch in acc:
        for k in range(30): acc[ch][k * 125000:k * 125000 + 100000] = True
    a_n = sum(1 / i for i in range(1, 1000)); annot = pd.read_csv(f"{tmp}/annot.tsv", sep="\t").set_index("gene_id"); rows, dele = [], []
    for idx, (gid, (ch, ex)) in enumerate(exons.items()):
        v = allv[ch]; L = sum(e - s + 1 for s, e in ex); accbp = sum(int(acc[ch][s - 1:e].sum()) for s, e in ex); n = 0; het = 0.0
        for s, e in ex:
            w = v[(v.p >= s) & (v.p <= e)]; w = w[acc[ch][w.p.to_numpy() - 1]]
            n += len(w); p = w.ac / w.an; het += float((2 * p * (1 - p) * w.an / (w.an - 1)).sum())
        rows.append(dict(gene_id=gid, gene_name=annot.loc[gid, "gene_name"], family_id=annot.loc[gid, "family_id"], family_name="x", strand="+", cds_length=L,
                         cds_ok=0 if idx % 17 == 0 else 1, gc="NA", gc1="NA", gc2="NA", gc3="NA", cpg_oe="NA", accessible_bp=accbp, accessible_frac=accbp / L,
                         n_snv=n, n_common=0, pi="{:.6g}".format(het / accbp) if accbp else "NA", theta="{:.6g}".format(n / a_n / accbp) if accbp else "NA", tajima_d="NA"))
        dele.append((gid, 0.8 if idx % 19 == 0 else 0.0))
    pd.DataFrame(rows).to_csv(f"{root}/pipelines/task2/results/genes_cds_all.tsv", sep="\t", index=False)
    pd.DataFrame(dele, columns=["gene_id", "frac_in_deletion"]).to_csv(f"{root}/pipelines/task2/results/genes_deletions.tsv", sep="\t", index=False)
    env = dict(os.environ, PROJECT=root, CHROMS="21 22"); env.pop("OUT", None)
    r = subprocess.run(["bash", f"{root}/pipelines/task1/pbs/run_task1.pbs"], env=env, capture_output=True, text=True)
    check("the PBS script runs end to end on a toy project", r.returncode == 0, (r.stdout[-300:] + r.stderr[-600:]))
    O = f"{root}/pipelines/task1/results"
    cmp_txt = open(f"{O}/comparison_task2.txt").read() if os.path.exists(f"{O}/comparison_task2.txt") else ""
    check("mini-task 1 and a task-2-like table agree exactly gene by gene (SNVs, accessible bases, pi, theta)", "all genes in both tables agree" in cmp_txt, cmp_txt[-400:])
    sel = set(pd.read_csv(f"{O}/genes/selected_genes.tsv", sep="\t").gene_id); bad = {g["gene_id"] for g in rows if g["cds_ok"] == 0} | {g for g, d in dele if d >= 0.5}
    gl = set(open(f"{O}/gene_list_task2.txt").read().split())
    check("genes failing the codon check or inside deletions are not analysed; selected genes are a subset of the task-2 gene list", not (sel & bad) and sel <= gl and len(sel) > 50, f"{len(sel)} selected")
    check("summary.md and qc_literature.txt are written", "Key numbers" in open(f"{O}/summary.md").read() and os.path.getsize(f"{O}/qc_literature.txt") > 0)
    d2 = pd.read_csv(f"{root}/pipelines/task2/results/genes_deletions.tsv", sep="\t"); d2["frac_b"] = 0.1; d2.to_csv(f"{root}/amb.tsv", sep="\t", index=False)
    r = subprocess.run([PY, f"{S}/gene_list_from_task2.py", "--genes-cds", f"{root}/pipelines/task2/results/genes_cds_all.tsv", "--deletions", f"{root}/amb.tsv", "--out", f"{root}/x.txt"], capture_output=True, text=True)
    check("an ambiguous deletion table is refused with a clear message", r.returncode != 0 and "--del-col" in (r.stderr + r.stdout))


if __name__ == "__main__":
    test_analytical(); ctx = test_random(); test_integration(*ctx)
    print(f"\n{sum(RES)} of {len(RES)} checks passed"); sys.exit(0 if all(RES) else 1)
