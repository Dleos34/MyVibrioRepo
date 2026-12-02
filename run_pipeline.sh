#!/usr/bin/env bash
# Run the whole vvhA pipeline, start to finish, from the repo root:
#     bash run_pipeline.sh
# Requires: python with biopython + matplotlib, and MAFFT.
set -e
echo "== Stage 1: fetch vvhA sequences from NCBI";     python scripts/01_fetch.py
echo "== Stage 2: align with MAFFT";                   bash   scripts/02_align.sh
echo "== Stage 3: detect SNPs in the core region";     python scripts/03_detect_snps.py
echo "== Stage 4: flag SNPs in primer sites";          python scripts/04_flag_primer_snps.py
echo "== Stage 5: build phylogenetic tree";            python scripts/05_build_tree.py
echo "== Stage 6: nucleotide diversity";               python scripts/06_diversity.py
echo "== Pipeline finished. Outputs are in results/"
