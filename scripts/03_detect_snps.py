#!/usr/bin/env python
"""Stage 3 -- Detect SNPs in the vvhA alignment.

Trims the alignment to its well-covered core (columns where >=90% of strains
have a base), then reports every position where strains differ.

INPUT:  results/vvhA_aligned.fasta
OUTPUT: results/snps.csv          (one row per variable position)
        results/vvhA_core.fasta   (alignment trimmed to the core, for the tree)
Run from the repo root:  python scripts/03_detect_snps.py
"""
from Bio import SeqIO
import csv

MIN_COVERAGE = 0.90   # keep columns where >=90% of strains have a base
MIN_MINOR = 2         # the rarer base must appear in >=2 strains to count as a SNP

records = list(SeqIO.parse("results/vvhA_aligned.fasta", "fasta"))
n = len(records)
L = len(records[0].seq)
seqs = [str(r.seq).upper() for r in records]

# 1. find well-covered columns (the comparable core)
core_cols = [j for j in range(L)
             if sum(s[j] not in "-." for s in seqs) / n >= MIN_COVERAGE]

# 2. write the trimmed core alignment (used by the tree stage)
with open("results/vvhA_core.fasta", "w") as f:
    for r, s in zip(records, seqs):
        f.write(f">{r.id}\n" + "".join(s[j] for j in core_cols) + "\n")

# 3. find SNPs in the core
snps = []
for pos, j in enumerate(core_cols, start=1):
    bases = [s[j] for s in seqs if s[j] in "ACGT"]
    counts = {b: bases.count(b) for b in set(bases)}
    if len(counts) > 1:
        ordered = sorted(counts.items(), key=lambda x: -x[1])
        if ordered[1][1] >= MIN_MINOR:
            snps.append({"core_position": pos,
                         "alignment_column": j + 1,
                         "alleles": "/".join(f"{b}:{c}" for b, c in ordered),
                         "minor_allele_count": ordered[1][1]})

with open("results/snps.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["core_position","alignment_column","alleles","minor_allele_count"])
    w.writeheader(); w.writerows(snps)

print(f"Alignment: {n} strains x {L} columns")
print(f"Well-covered core: {len(core_cols)} columns (>= {int(MIN_COVERAGE*100)}% coverage)")
print(f"SNPs found (minor allele in >= {MIN_MINOR} strains): {len(snps)}")
print("Wrote results/snps.csv and results/vvhA_core.fasta")
