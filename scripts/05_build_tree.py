#!/usr/bin/env python
"""Stage 5 -- Build a phylogenetic tree of the vvhA strains.

Builds a neighbor-joining tree from the trimmed core alignment, then saves
the tree (Newick) and a figure.

INPUT:  results/vvhA_core.fasta
OUTPUT: results/tree.nwk, results/tree.png
Run from the repo root:  python scripts/05_build_tree.py
"""
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

aln = AlignIO.read("results/vvhA_core.fasta", "fasta")
print(f"Loaded {len(aln)} strains x {aln.get_alignment_length()} bp core")

# 1. pairwise distances, then a neighbor-joining tree
dm = DistanceCalculator("identity").get_distance(aln)
tree = DistanceTreeConstructor().nj(dm)
tree.ladderize()

# 2. save the tree itself (Newick text format)
Phylo.write(tree, "results/tree.nwk", "newick")

# 3. draw a figure (tall so all tip labels stay legible; hide internal labels)
fig = plt.figure(figsize=(10, 22))
ax = fig.add_subplot(1, 1, 1)
Phylo.draw(tree, axes=ax, do_show=False,
           label_func=lambda c: c.name if c.is_terminal() else "")
fig.savefig("results/tree.png", dpi=150, bbox_inches="tight")
print("Wrote results/tree.nwk and results/tree.png")
