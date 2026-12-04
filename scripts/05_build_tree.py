#!/usr/bin/env python
"""Stage 5 -- Build and draw a phylogenetic tree of the vvhA core region.

Distance = proportion of differing bases between two strains (p-distance),
counting only sites where both strains have a real base. The tree is built
with neighbor-joining and rooted at its midpoint.

Two figures are written:
  results/tree.png          every strain labelled (the full record)
  results/tree_flagged.png  only primer-risk strains labelled (for slides)

Both use a SCALE BAR rather than an x-axis. A phylogram's horizontal axis is
cumulative distance FROM THE ROOT, which is easily misread as the pairwise
p-distance between two strains; a scale bar states the unit without implying
an origin. Vertical position carries no meaning, it is only layout.

INPUT:  results/vvhA_core.fasta, results/primer_mismatch_by_strain.csv,
        data/references/vvhA.fasta (for strain names)
OUTPUT: results/tree.nwk, results/tree.png, results/tree_flagged.png
Run from the repo root:  python scripts/05_build_tree.py
"""
import csv
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from Bio import SeqIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

NAVY, ROSE, IVORY, GREY = "#1F3A5F", "#B5525A", "#FBF8F1", "#6B7686"

# --- readable labels: strain / isolate name where there is one ----------------
labels, full = {}, {}
for r in SeqIO.parse("data/references/vvhA.fasta", "fasta"):
    m = re.search(r"(?:strain|isolate|clone)\s+(\S+)", r.description)
    labels[r.id] = m.group(1) if m else r.id
    full[r.id] = f"{r.id} {m.group(1)}" if m else r.id

# --- strains flagged in Stage 4 -----------------------------------------------
risky = set()
with open("results/primer_mismatch_by_strain.csv") as f:
    for row in csv.DictReader(f):
        if any(v not in ("0", "no data") for k, v in row.items() if k != "strain"):
            risky.add(row["strain"])

# --- pairwise p-distances ------------------------------------------------------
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

for clade in tree.get_nonterminals():
    clade.name = None                      # hide internal node labels
for clade in tree.find_clades():
    clade.color = NAVY                     # uniform colour: branch lengths stay honest

# --- figure 1: every strain labelled ------------------------------------------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12})
fig = plt.figure(figsize=(9, 0.17 * len(names) + 1.5))
ax = fig.add_subplot(1, 1, 1)
Phylo.draw(tree, axes=ax, do_show=False,
           label_func=lambda c: full.get(c.name, c.name) if c.is_terminal() else None,
           label_colors=lambda l: ROSE if l.split()[0] in risky else "black")
ax.set_title("vvhA core region, neighbor-joining tree "
             "(rose = primer-site mismatch)")
ax.set_xlabel("substitutions per site, from the root")
ax.set_ylabel(""); ax.set_yticks([])
for t_ in ax.texts:
    t_.set_fontsize(6)
fig.tight_layout()
fig.savefig("results/tree.png", dpi=200)
plt.close(fig)

# --- figure 2: slide version, flagged strains only ----------------------------
def lab(c):
    if not (c.is_terminal() and c.name in risky):
        return None
    n = labels.get(c.name, c.name)
    if n == "VvMBC33":
        return None                        # identical core sequence to VvMBC80
    if n == "VvMBC80":
        return "   VvMBC80 / VvMBC33"
    return "   " + n

plt.rcParams.update({"font.size": 13})
fig = plt.figure(figsize=(10.5, 8.6))
fig.patch.set_facecolor(IVORY)
ax = fig.add_axes([0.02, 0.11, 0.96, 0.87])    # clear band at the bottom
ax.set_facecolor(IVORY)
Phylo.draw(tree, axes=ax, do_show=False, label_func=lab,
           label_colors=lambda l: ROSE)

xs, ys = [], []
for i, c in enumerate(tree.get_terminals(), start=1):
    if c.name in risky:
        xs.append(tree.distance(c)); ys.append(i)
ax.plot(xs, ys, "o", ms=8, color=ROSE, zorder=5, clip_on=False)

for s in ("top", "right", "left", "bottom"):
    ax.spines[s].set_visible(False)
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(""); ax.set_ylabel("")

BAR = 0.005
x0, x1 = ax.get_xlim()
bx0 = 0.06
bx1 = bx0 + (BAR / (x1 - x0)) * 0.96
by = 0.065
fig.add_artist(Line2D([bx0, bx1], [by, by], color=NAVY, lw=2.5))
for e in (bx0, bx1):
    fig.add_artist(Line2D([e, e], [by - 0.012, by + 0.012], color=NAVY, lw=2.5))
fig.text((bx0 + bx1) / 2, by - 0.032, f"{BAR} substitutions per site",
         ha="center", va="top", color=NAVY, fontsize=12)

ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=9, color=ROSE,
                          label="primer-site mismatch")],
          loc="center left", bbox_to_anchor=(0.03, 0.55),
          frameon=False, fontsize=13, labelcolor=NAVY, handletextpad=0.6)

deep = tree.root.clades[0]
n_deep = len(deep.get_terminals())
n_flag = sum(1 for c in deep.get_terminals() if c.name in risky)
ax.annotate(f"deeply divergent clade\n{n_deep} strains, "
            f"{'none flagged' if n_flag == 0 else str(n_flag) + ' flagged'}",
            xy=(0.07, 0.90), xycoords="axes fraction",
            color=GREY, fontsize=11.5, ha="left", va="center")

fig.savefig("results/tree_flagged.png", dpi=160, facecolor=fig.get_facecolor())
plt.close(fig)

print(f"Tree of {len(names)} strains -> results/tree.nwk")
print(f"  results/tree.png          all strains labelled")
print(f"  results/tree_flagged.png  {len(risky)} primer-risk strains labelled")
print(f"  deeply divergent clade: {n_deep} strains, {n_flag} flagged")
