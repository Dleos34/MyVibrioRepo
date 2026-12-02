# An Automated Pipeline for Detecting Primer-Site SNPs and Classifying *Vibrio vulnificus* Strains

Daniel A. Leos Jr. | MS Biology, TAMU-CC | Research Advisor: Dr. Gregory Buck
MARB 6360 / BIOL 5360, Computation for 21st Century Biologists (Dr. Chris Bird)

## Problem

PCR detection of *V. vulnificus* depends on primers binding the hemolysin gene
*vvhA*. A single-nucleotide polymorphism (SNP) inside a primer binding site can
weaken or block binding, so a strain can be missed. Allelic variation in the same
gene also records how strains are related. Checking this by hand across dozens of
sequences is slow and error-prone, so this project automates it.

## Hypotheses

- **H1:** Some strains carry SNPs within the vvhA primer binding sites that can be
  detected and flagged as primer-failure risks.
- **H2:** Allelic variation in vvhA is sufficient to resolve strains into distinct
  groups.

## Solution strategy

A six-stage **bash + Python** pipeline that goes from an NCBI query to a SNP
catalog, a primer-risk report, a phylogenetic tree, and a diversity statistic.
Every stage reads the previous stage's output file, so the whole analysis reruns
with one command. Data stay as plain-text FASTA/CSV throughout, with no manual
spreadsheet steps.

```mermaid
flowchart LR
    A[NCBI nuccore<br/>vvhA query] -->|01_fetch.py| B[94 vvhA<br/>sequences]
    B -->|02_align.sh<br/>MAFFT| C[Multiple<br/>alignment]
    C -->|03_detect_snps.py| D[383 bp core<br/>+ SNP table]
    D -->|04_flag_primer_snps.py| E[Primer-site<br/>risk report]
    D -->|05_build_tree.py| F[NJ tree<br/>figure]
    E --> F
    D -->|06_diversity.py| G[Nucleotide<br/>diversity]
```

## Data

- **Sequences:** *vvhA* records for *V. vulnificus* from NCBI GenBank (nuccore),
  query `Vibrio vulnificus[Organism] AND vvhA[Gene] AND 500:2500[SLEN]`.
  The length filter matters: without it the query also returns whole-genome
  assemblies that merely contain vvhA, which cannot be aligned against a ~1 kb
  gene. It reduced 154 raw hits to **94 gene-sized records** (527–1924 bp).
- **Reference strain:** OQ721862.1, *V. vulnificus* strain SAP027 (deposited
  2023), used to anchor primer coordinates. It is the most recent record in the
  set that contains both primer sites intact.
- **Primers:** L-vvh `5'-TTCCAACTTCAAACCGAACTATGA-3'` and
  R-vvh `5'-ATTCCAGTCGATGCGAATACGTTG-3'` (205 bp product), from Panicker,
  Myers & Bej (2004). Stored in `data/primers/vvhA_primers.tsv`.

## Pipeline (how the code works)

| Stage | Script | What it does | Output |
|-------|--------|--------------|--------|
| 1 | `scripts/01_fetch.py` | Searches NCBI with Biopython `Entrez` and downloads matching records as FASTA | `data/references/vvhA.fasta` |
| 2 | `scripts/02_align.sh` | Aligns all sequences with MAFFT (`--auto`) | `results/vvhA_aligned.fasta` |
| 3 | `scripts/03_detect_snps.py` | Keeps alignment columns covered by ≥90% of strains (the shared core), then reports positions where strains differ and the rarer base occurs in ≥2 strains | `results/snps.csv`, `results/vvhA_core.fasta` |
| 4 | `scripts/04_flag_primer_snps.py` | Locates each primer on the reference strain, maps it into the alignment, counts mismatches per strain, and records each mismatch's distance from the primer's 3′ end | `results/primer_site_snps.csv`, `results/primer_mismatch_by_strain.csv` |
| 5 | `scripts/05_build_tree.py` | Pairwise p-distances (gap sites skipped), neighbor-joining tree, midpoint root; primer-risk strains drawn in red | `results/tree.nwk`, `results/tree.png` |
| 6 | `scripts/06_diversity.py` | Nucleotide diversity (π), segregating sites, distinct haplotypes | `results/diversity.txt` |

### Run it

```bash
bash run_pipeline.sh
```

Requirements: Python 3 with `biopython` and `matplotlib`; MAFFT
(`conda install -c bioconda mafft`). Run from the repository root.

## Results

**Core region.** The 94 sequences are partial coding sequences of different
lengths, so they fully overlap only in a shared core of **383 bp** (alignment
columns covered by ≥90% of strains). All comparisons use this core.

**H2, allelic variation.** The core contains **39 SNPs** where the rarer base
appears in at least two strains, **48 segregating sites** in total, and **47
distinct haplotypes** among 94 strains. Nucleotide diversity is
**π = 0.0179**, about 1.8 differences per 100 bp between two random strains.
The tree resolves several distinct clusters, so vvhA variation does separate
strains. Whether those clusters match known types such as clinical versus
environmental cannot be tested with vvhA alone, because that classification is
based on *vcgC/vcgE*.

**H1, primer-site SNPs.** All 94 strains cover both primer sites.
**7 of 94 strains (7.4%) carry at least one mismatch:** 2 at L-vvh and 7 at
R-vvh. Two shared SNPs fall inside R-vvh (C→T in 4 strains and T→A in 3
strains). Every mismatch lies **9 or more bases from the primer's 3′ end**, outside
the last ~5 bases where mismatches most strongly block extension, so these
strains are more likely to amplify with reduced efficiency than to fail
outright. The highest-risk strain is **KF255392.1 (VvMBC104)**, with 3 mismatches
across both primers.

![vvhA neighbor-joining tree](results/tree.png)

## Limitations and next steps

- NCBI records are partial vvhA sequences, mostly deposited before 2021, so the
  analysis is restricted to a 383 bp core.
- Lab isolates (Buck lab, CREST HPC) were not included. Their whole-genome
  assemblies could be run through the same pipeline by extracting vvhA first.
- Primer-risk predictions are computational and would need wet-lab PCR
  confirmation on the flagged strains.
- The pipeline is gene-agnostic: changing the query and primer file applies it to
  *vcgC/vcgE* or *ompU*, which would test clinical/environmental grouping directly.

## References

- Panicker G, Myers ML, Bej AK. 2004. Rapid detection of *Vibrio vulnificus* in
  shellfish and Gulf of Mexico water by real-time PCR. *Appl Environ Microbiol*
  70(1):498–507.
- Katoh K, Standley DM. 2013. MAFFT multiple sequence alignment software
  version 7. *Mol Biol Evol* 30(4):772–780.
- Cock PJA et al. 2009. Biopython: freely available Python tools for
  computational molecular biology and bioinformatics. *Bioinformatics*
  25(11):1422–1423.
