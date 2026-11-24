# An Automated Pipeline for Detecting Primer-Site SNPs and Classifying *Vibrio vulnificus* Strains

Daniel A. Leos Jr. | MS Biology, TAMU-CC | Research Advisor: Dr. Gregory Buck
BIOL 4360/5360 / MARB 6360 (Dr. Chris Bird)

## Problem
A SNP inside a primer binding site can stop a primer from binding, causing a
strain to be missed in PCR. Allelic variation across genes also separates strain
types (e.g., clinical vs. environmental). This pipeline automates both analyses
so the work is transparent and repeatable.

## Hypotheses
- **H1:** Some strains carry SNPs within primer binding sites that can be detected
  and flagged as primer-failure risks.
- **H2:** Allelic variation is sufficient to resolve strains into distinct
  phylogenetic groups consistent with known types.

## Solution strategy
An automated **bash + Python + R** pipeline that takes raw *V. vulnificus* gene
sequences (FASTA), detects SNPs, flags the ones inside primer binding sites, and
builds a phylogenetic tree to classify strains. Raw data stays as plain-text
FASTA, no spreadsheet steps. Built gene-agnostic; starts with one gene as a
proof of concept, then generalizes.

## Data
- *V. vulnificus* sequences from NCBI (and, as a stretch, lab isolates from the
  CREST HPC: NOAA, inherited, local), in FASTA.
- Candidate genes: vcgC / vcgE, ompU, vvhA. Proof-of-concept gene: **vvhA**.
- Primer sequences: `data/primers/`.

## Pipeline (how the code works)
| Stage | Script | Does | Tools |
|-------|--------|------|-------|
| 1 | `scripts/01_fetch.py` | Pull vvhA sequences from NCBI | Biopython |
| 2 | `scripts/02_align.sh` | Align sequences | MAFFT |
| 3 | `scripts/03_detect_snps.py` | Find SNP positions in the alignment | Python |
| 4 | `scripts/04_flag_primer_snps.py` | Map primers, flag SNPs in binding sites | Python |
| 5 | `scripts/05_build_tree.R` | Build + draw the phylogenetic tree | R: ape, phangorn |
| 6 | `scripts/06_diversity.py` | Compute nucleotide diversity | Python |

Run the whole thing with `bash run_pipeline.sh`.

## Flowchart
_TODO: add a simple flowchart (NCBI -> FASTA -> align -> SNPs -> primer flags -> tree -> figures)._

## Results
_TODO: tree figure, SNP/primer report, and a summary statistic (nucleotide diversity)._
