#!/usr/bin/env python
"""Stage 5 -- Build and draw a phylogenetic tree of the vvhA core region.

Distance = proportion of differing bases between two strains (p-distance),
counting only sites where both strains have a real base. The tree is built
with neighbor-joining and rooted at its midpoint. Strains carrying a primer
mismatch (from Stage 4) are drawn in red so Hypotheses 1 and 2 share one figure.

INPUT:  results/vvhA_core.fasta, results/primer_mismatch_by_strain.csv,
        data/references/vvhA.fasta (for strain names)
OUTPUT: results/tree.nwk (tree file), results/tree.png (figure)
Run from the repo root:  python scripts/05_build_tree.py
"""
import csv
import re
import matplotlib
matplotlib.use("Agg")                     # draw to a file, no window needed
import matplotlib.pyplot as plt
from Bio import SeqIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

# --- readable labels: accession + strain/isolate name -------------------------
labels = {}
for r in SeqIO.parse("data/references/vvhA.fasta", "fasta"):
    m = re.search(r"(?:strain|isolate|clone)\s+(\S+)", r.description)
    labels[r.id] = f"{r.id} {m.group(1)}" if m else r.id

# --- strains flagged in Stage 4 -------------------------------------------------
risky = set()
with open("results/primer_mismatch_by_strain.csv") as f:
    for row in csv.DictReader(f):
        if any(v not in ("0", "no data") for k, v in row.items() if k != "strain"):
            risky.add(row["strain"])

# --- pairwise p-distances --------------------------------------------------------
recs = list(SeqIO.parse("results/vvhA_core.fasta", "fasta"))
names = [r.id for r in recs]
seqs = [str(r.seq).upper() for r in recs]

def p_distance(a, b):
    shared = [(x, y) for x, y in zip(a, b) if x in "ACGT" and y in "ACGT"]
    return sum(x != y for x, y in shared) / len(shared) if shared else 0.0

matrix = [[p_distance(seqs[i], seqs[j]) for j in range(i)] + [0.0]
          for i in range(len(seqs))]
tree = DistanceTreeConstructor().nj(DistanceMatrix(names, matrix))
tree.root_at_midpoint()
Phylo.write(tree, "results/tree.nwk", "newick")

# --- draw ------------------------------------------------------------------------
risky_labels = set()
for clade in tree.get_terminals():
    if clade.name in risky:
        clade.color = "red"
        risky_labels.add(labels.get(clade.name, clade.name))
    clade.name = labels.get(clade.name, clade.name)
for clade in tree.get_nonterminals():
    clade.name = None                     # hide internal node labels

fig = plt.figure(figsize=(9, 0.17 * len(names) + 1.5))
ax = fig.add_subplot(1, 1, 1)
Phylo.draw(tree, axes=ax, do_show=False,
           label_func=lambda c: c.name if c.is_terminal() else None,
           label_colors=lambda label: "red" if label in risky_labels else "black")
ax.set_title("vvhA core region, neighbor-joining tree (red = primer-site mismatch)")
ax.set_xlabel("p-distance (substitutions per site)")
ax.set_ylabel("")
ax.set_yticks([])
for t in ax.texts:
    t.set_fontsize(6)
fig.tight_layout()
fig.savefig("results/tree.png", dpi=200)
print(f"Tree of {len(names)} strains -> results/tree.nwk, results/tree.png "
      f"({len(risky)} primer-risk strains in red)")
