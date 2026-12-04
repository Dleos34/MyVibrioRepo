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
This matches the value reported for vvhA in 115 isolates by Sanjuán et al.
(2011), π = 0.018, obtained with different data and methods.
The tree resolves several distinct clusters, so vvhA variation does separate
strains. Whether those clusters match known types such as clinical versus
environmental cannot be tested with vvhA alone, because that classification is
based on *vcgC/vcgE*.

**H1, primer-site SNPs.** All 94 strains cover both primer sites.
**7 of 94 strains (7.4%) carry at least one mismatch:** 2 at L-vvh and 7 at
R-vvh. Two shared SNPs fall inside R-vvh (C→T in 4 strains and T→A in 3
strains). Every mismatch lies **9 or more bases from the primer's 3′ end**, outside
the last ~5 bases where mismatches most strongly block extension. In qPCR
experiments, a mismatch at the 3′-terminal base delayed detection by about 5.2
cycles on average, while mismatches 3–5 bases in averaged under 1 cycle
(Stadhouders et al. 2010). Internal mismatches are not always harmless, though:
some shifted Ct by up to ~6 cycles, and one 10 bases from the 3′ end cost 6.8
cycles (Zimmermann et al. 2021). These strains are therefore lower risk than a
3′-end mismatch would be, but the prediction needs wet-lab testing. The
highest-risk strain is **KF255392.1 (VvMBC104)**, with 3 mismatches across both
primers.

Flagged strains are spread across several clusters of the tree rather than one
lineage, so primer risk cannot be predicted from strain grouping alone.

![vvhA neighbor-joining tree](results/tree.png)

## Related tools

This is not the only way to check primers against sequence data, and the
existing tools answer adjacent but different questions.

| Tool | Question it answers | Availability |
|------|--------------------|--------------|
| [Primer-BLAST](https://www.ncbi.nlm.nih.gov/tools/primer-blast/) (Ye et al. 2012) | **Specificity**: will these primers amplify something they should not? | Free, NCBI |
| [thermoNucleotideBLAST](https://public.lanl.gov/jgans/tntblast/tntblast_doc.html) (Gans, LANL) | **Thermodynamic in silico PCR**: will this primer pair amplify this target at a given temperature? Uses SantaLucia nearest-neighbour parameters and supports mismatches and a 3′ clamp. | Free, BSD licence |
| Visual OMP / DNA Software (SantaLucia lab) | Full thermodynamic assay design and optimisation | Commercial licence |

What this pipeline does that those do not: it asks a **population-level
inclusivity** question. Rather than predicting whether one reaction works on
one template, it takes every deposited sequence of the target gene, finds which
strains carry variation beneath each primer, records the distance of each
mismatch from the 3′ end, and places those strains on a phylogeny. The outputs
are a SNP table, a per-strain mismatch report and a tree, not an amplicon
prediction.

What those tools do better: they model **duplex thermodynamics**. This pipeline
counts mismatches and measures their position. It does not compute ΔG or Tm, so
a G·T wobble and a C·C mismatch at the same position are scored identically
even though their destabilising effects differ substantially. See next steps.

## Limitations and next steps

- NCBI records are partial vvhA sequences, mostly deposited before 2021, so the
  analysis is restricted to a 383 bp core.
- Lab isolates (Buck lab, CREST HPC) were not included. Their whole-genome
  assemblies could be run through the same pipeline by extracting vvhA first.
- Primer-risk predictions are computational and would need wet-lab PCR
  confirmation on the flagged strains.
- The pipeline is gene-agnostic: changing the query and primer file applies it to
  *vcgC/vcgE* or *ompU*, which would test clinical/environmental grouping directly.
  Even so, clinical isolates are spread across both vcg lineages (Kling et al. 2022).
- NCBI adds records over time, so a rerun may fetch more sequences. Saving the
  accession list would freeze the dataset.
- **Mismatches are counted, not weighted.** The current scoring treats every
  mismatch at a given position as equivalent. In reality the destabilisation
  depends on the mismatch type (G·T wobble versus C·C), on the flanking
  sequence, and on local GC content. The natural next version replaces the
  mismatch count with a thermodynamic score: calculate ΔG and Tm for each
  primer-template duplex using nearest-neighbour parameters, so that the
  severity of a mismatch, and not merely its distance from the 3′ end, drives
  the risk call. thermoNucleotideBLAST already implements this machinery and
  could be called from Stage 4.

## Context

*V. vulnificus* wound infections in the Eastern US rose about eightfold from 1988
to 2018 as their range shifted north (Archer et al. 2023). vvhA remains the
standard PCR target (Di Maro et al. 2024), new vvhA primers are still designed
from few sequences (Hu et al. 2022), and assay guidelines recommend checking
primers in silico against all known sequences (SantaLucia et al. 2020).

That check is recommended but rarely performed routinely. The tools that come
closest are either commercial, or framed around predicting a single reaction
against a single template rather than auditing an assay against the whole
deposited population of its target. This pipeline provides that population-level
audit, free and in one command, and re-queries NCBI on every run so the answer
stays current as new sequences are deposited.

## Presentation

Slides from the Dec 4, 2026 class presentation: [`presentation/vvhA_pipeline_slides.pdf`](presentation/vvhA_pipeline_slides.pdf)

## References

- Archer EJ, Baker-Austin C, Osborn TJ, et al. 2023. Climate warming and
  increasing *Vibrio vulnificus* infections in North America. *Sci Rep* 13:3893.
- Cock PJA et al. 2009. Biopython: freely available Python tools for
  computational molecular biology and bioinformatics. *Bioinformatics*
  25(11):1422–1423.
- Di Maro O, Proroga YTR, Castellano S, et al. 2024. Detection of pathogenic
  *Vibrio* spp. in foods: PCR-based screening strategy in bivalve mollusks.
  *Ital J Food Saf* 13(1):11635.
- Hu L, Fu Y, Zhang S, et al. 2022. Droplet digital PCR with propidium
  monoazide for detection of live *V. vulnificus* in plasma. *Front Microbiol*
  13:927285.
- Katoh K, Standley DM. 2013. MAFFT multiple sequence alignment software
  version 7. *Mol Biol Evol* 30(4):772–780.
- Kling K, Trinh SA, Leyn SA, et al. 2022. Genetic divergence of *Vibrio
  vulnificus* clinical isolates with mild to severe outcomes. *mBio*
  13(5):e01500-22.
- Nei M. 1987. *Molecular Evolutionary Genetics*. Columbia University Press.
- Panicker G, Myers ML, Bej AK. 2004. Rapid detection of *Vibrio vulnificus* in
  shellfish and Gulf of Mexico water by real-time PCR. *Appl Environ Microbiol*
  70(1):498–507.
- Gans JD. thermoNucleotideBLAST. Los Alamos National Laboratory.
  https://public.lanl.gov/jgans/tntblast/tntblast_doc.html (BSD licence).
- Saitou N, Nei M. 1987. The neighbor-joining method: a new method for
  reconstructing phylogenetic trees. *Mol Biol Evol* 4(4):406–425.
- Sanjuán E, González-Candelas F, Amaro C. 2011. Polyphyletic origin of *Vibrio
  vulnificus* biotype 2 as revealed by sequence-based analysis. *Appl Environ
  Microbiol* 77(2):688–695.
- SantaLucia J Jr, Sozhamannan S, Gans JD, et al. 2020. Appendix Q:
  Recommendations for developing molecular assays for microbial pathogen
  detection using modern in silico approaches. *J AOAC Int* 103(4):882–899.
- Ye J, Coulouris G, Zaretskaya I, et al. 2012. Primer-BLAST: a tool to design
  target-specific primers for polymerase chain reaction. *BMC Bioinformatics*
  13:134.
- Stadhouders R, Pas SD, Anber J, et al. 2010. The effect of primer-template
  mismatches on the detection and quantification of nucleic acids using the 5′
  nuclease assay. *J Mol Diagn* 12(1):109–117.
- Zimmermann F, Urban M, Krüger C, et al. 2021. In vitro evaluation of the
  effect of mutations in primer binding sites on detection of SARS-CoV-2 by
  RT-qPCR. *J Virol Methods* 299:114352.
