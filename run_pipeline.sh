#!/usr/bin/env bash
# Run the whole pipeline in order. Fill in the stages as they're built.
set -e
python  scripts/01_fetch.py
bash    scripts/02_align.sh
python  scripts/03_detect_snps.py
python  scripts/04_flag_primer_snps.py
Rscript scripts/05_build_tree.R
python  scripts/06_diversity.py
echo "pipeline finished"
