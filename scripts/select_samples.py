#!/usr/bin/env python3
"""
Select N_PER_SUPERPOP unrelated 1000 Genomes individuals per super-population.

* Pool = the 2,504 unrelated phase-3 individuals (no trio children/relatives)
  that are also present in the high-coverage phased VCF.
* Within each super-population the individuals are spread as evenly as
  possible over its populations (e.g. AFR has 7 populations -> 14-15 each).
* KEEP_PREVIOUS=1 keeps the original 100 individuals (if eligible), so the
  earlier results are a subset of the new ones.
* Random choice uses a fixed SEED -> the same input always gives the same list.

Standard library only; run through select_samples.sh (needs config.sh variables).
"""
import gzip
import os
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path


def env(name):
    value = os.environ.get(name)
    if not value:
        sys.exit(f"ERROR: {name} is not set - run via select_samples.sh "
                 f"or 'source scripts/config.sh' first")
    return value


PANEL = Path(env("KGP_PANEL"))
REF_VCF = Path(env("REF_VCF"))
PREVIOUS = Path(env("PREVIOUS_SAMPLES"))
OUT_SAMPLES = Path(env("SAMPLES"))
OUT_META = Path(env("SAMPLE_META"))
OUT_SUMMARY = Path(env("SELECTION_SUMMARY"))
N_PER = int(env("N_PER_SUPERPOP"))
SUPERPOPS = env("SUPERPOPS").split()
SEED = int(env("SEED"))
KEEP_PREVIOUS = env("KEEP_PREVIOUS") == "1"


def vcf_samples(path):
    """Sample IDs from the #CHROM header line of a (bgzipped) VCF."""
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    sys.exit(f"ERROR: no #CHROM header in {path}")


# 1. Eligible pool --------------------------------------------------------
in_vcf = set(vcf_samples(REF_VCF))

panel = {}  # sample -> (pop, super_pop, sex)
with PANEL.open() as f:
    header = f.readline().split()
    try:
        col = {k: header.index(k) for k in ("sample", "pop", "super_pop", "gender")}
    except ValueError:
        sys.exit(f"ERROR: unexpected panel header: {header}")
    for line in f:
        parts = line.split()
        if parts:
            panel[parts[col["sample"]]] = (
                parts[col["pop"]], parts[col["super_pop"]], parts[col["gender"]]
            )

eligible = {s: v for s, v in panel.items() if s in in_vcf}
missing_from_vcf = sorted(set(panel) - in_vcf)

unknown_sp = {v[1] for v in eligible.values()} - set(SUPERPOPS)
if unknown_sp:
    sys.exit(f"ERROR: unexpected super-populations in panel: {unknown_sp}")

# 2. Previous selection --------------------------------------------------
previous, dropped_previous = [], []
if KEEP_PREVIOUS and PREVIOUS.exists():
    for s in PREVIOUS.read_text().split():
        (previous if s in eligible else dropped_previous).append(s)

# 3. Per-population quotas + random draw --------------------------------
rng = random.Random(SEED)
selected = []

for sp in SUPERPOPS:
    by_pop = defaultdict(list)
    for s, (pop, spop, _) in eligible.items():
        if spop == sp:
            by_pop[pop].append(s)
    pops = sorted(by_pop)
    capacity = {p: len(by_pop[p]) for p in pops}

    if sum(capacity.values()) < N_PER:
        sys.exit(f"ERROR: {sp} has only {sum(capacity.values())} eligible "
                 f"individuals, {N_PER} requested")

    forced = defaultdict(list)
    for s in previous:
        pop, spop, _ = eligible[s]
        if spop == sp:
            forced[pop].append(s)

    quota = Counter({p: len(forced[p]) for p in pops})
    if sum(quota.values()) > N_PER:
        sys.exit(f"ERROR: {sp} already has {sum(quota.values())} previous "
                 f"individuals, more than N_PER_SUPERPOP={N_PER}")

    # Water-filling: always give the next slot to the smallest population
    # that still has free individuals -> as even as possible.
    for _ in range(N_PER - sum(quota.values())):
        open_pops = [p for p in pops if quota[p] < capacity[p]]
        p = min(open_pops, key=lambda x: (quota[x], x))
        quota[p] += 1

    for p in pops:
        pool = sorted(set(by_pop[p]) - set(forced[p]))
        draw = rng.sample(pool, quota[p] - len(forced[p]))
        selected.extend(forced[p] + draw)

# 4. Checks ------------------------------------------------------------------
expected = N_PER * len(SUPERPOPS)
if len(selected) != expected or len(set(selected)) != expected:
    sys.exit(f"ERROR: selected {len(selected)} ({len(set(selected))} unique), "
             f"expected {expected}")

selected.sort(key=lambda s: (eligible[s][1], eligible[s][0], s))

# 5. Outputs -----------------------------------------------------------------
OUT_SAMPLES.write_text("\n".join(selected) + "\n")
with OUT_META.open("w") as f:
    f.write("sample\tpop\tsuper_pop\tsex\n")
    for s in selected:
        pop, sp, sex = eligible[s]
        f.write(f"{s}\t{pop}\t{sp}\t{sex}\n")

lines = [
    "=== Sample selection ===",
    f"Panel (unrelated phase 3): {len(panel):,} | in VCF: {len(eligible):,} "
    f"| missing from VCF: {len(missing_from_vcf)}",
    f"Seed: {SEED} | per super-population: {N_PER} | total: {len(selected)}",
    f"Previous samples kept: {len(previous)}"
    + (f" | dropped (related or not in VCF): {len(dropped_previous)} "
       f"{dropped_previous}" if dropped_previous else ""),
    "",
    "super_pop  pop  n  (female/male)",
]
for sp in SUPERPOPS:
    rows = [s for s in selected if eligible[s][1] == sp]
    sex = Counter(eligible[s][2] for s in rows)
    lines.append(f"{sp}  total {len(rows)}  "
                 f"(F {sex.get('female', 0)} / M {sex.get('male', 0)})")
    for pop, n in sorted(Counter(eligible[s][0] for s in rows).items()):
        lines.append(f"    {pop}  {n}")
lines += ["", f"Samples:  {OUT_SAMPLES}", f"Metadata: {OUT_META}"]

OUT_SUMMARY.write_text("\n".join(lines) + "\n")
print("\n".join(lines))
