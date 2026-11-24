#!/usr/bin/env bash
# Stage 2 -- Align the vvhA sequences with MAFFT.
# INPUT:  data/references/vvhA.fasta    (the 94 sequences from Stage 1)
# OUTPUT: results/vvhA_aligned.fasta
#
# Install MAFFT once if you don't have it:
#     conda install -c bioconda mafft
#
# Run from the repo root:   bash scripts/02_align.sh

set -e
mafft --auto data/references/vvhA.fasta > results/vvhA_aligned.fasta
n=$(grep -c '^>' results/vvhA_aligned.fasta)
echo "Aligned $n sequences -> results/vvhA_aligned.fasta"
