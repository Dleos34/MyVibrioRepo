#!/usr/bin/env python
"""Stage 6 -- Nucleotide diversity (pi) of the vvhA core alignment.

Nucleotide diversity (pi) = the average fraction of sites that differ between
two randomly chosen sequences, averaged over every pair. A standard summary of
how genetically variable the gene is across strains.

INPUT:  results/vvhA_core.fasta
OUTPUT: prints pi and writes results/diversity.txt
Run from the repo root:  python scripts/06_diversity.py
"""
from Bio import SeqIO
from itertools import combinations

records = list(SeqIO.parse("results/vvhA_core.fasta", "fasta"))
seqs = [str(r.seq).upper() for r in records]
n = len(seqs)

total, pairs = 0.0, 0
for a, b in combinations(seqs, 2):
    diff = comparable = 0
    for x, y in zip(a, b):
        if x in "ACGT" and y in "ACGT":   # only compare where both have a base
            comparable += 1
            if x != y:
                diff += 1
    if comparable:
        total += diff / comparable
        pairs += 1

pi = total / pairs
print(f"Sequences: {n}")
print(f"Pairwise comparisons: {pairs}")
print(f"Nucleotide diversity (pi): {pi:.5f}")
with open("results/diversity.txt", "w") as f:
    f.write(f"Nucleotide diversity (pi) of the vvhA core = {pi:.5f}\n")
    f.write(f"Based on {n} sequences and {pairs} pairwise comparisons.\n")
