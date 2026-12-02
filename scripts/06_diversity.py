#!/usr/bin/env python
"""Stage 6 -- Summary statistics for vvhA diversity.

Nucleotide diversity (pi) = the average proportion of sites that differ
between any two strains. Also reports segregating (variable) sites and the
number of distinct sequences (haplotypes) in the core region.

INPUT:  results/vvhA_core.fasta
OUTPUT: results/diversity.txt
Run from the repo root:  python scripts/06_diversity.py
"""
from itertools import combinations
from Bio import SeqIO

seqs = [str(r.seq).upper() for r in SeqIO.parse("results/vvhA_core.fasta", "fasta")]
n, L = len(seqs), len(seqs[0])

# pi: average pairwise p-distance, using sites where both strains have a base
dists = []
for a, b in combinations(seqs, 2):
    shared = [(x, y) for x, y in zip(a, b) if x in "ACGT" and y in "ACGT"]
    if shared:
        dists.append(sum(x != y for x, y in shared) / len(shared))
pi = sum(dists) / len(dists)

# segregating sites: columns with more than one base present
seg = sum(1 for j in range(L) if len({s[j] for s in seqs if s[j] in "ACGT"}) > 1)

# haplotypes: distinct sequences, ignoring gap characters
haplotypes = len({s.replace("-", "") for s in seqs})

report = (f"Strains analyzed:          {n}\n"
          f"Core region length:        {L} bp\n"
          f"Segregating sites:         {seg}\n"
          f"Distinct haplotypes:       {haplotypes}\n"
          f"Nucleotide diversity (pi): {pi:.4f}  "
          f"(~{pi*100:.2f} differences per 100 bp between two random strains)\n")
open("results/diversity.txt", "w").write(report)
print(report, end="")
