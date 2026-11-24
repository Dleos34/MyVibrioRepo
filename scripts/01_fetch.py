#!/usr/bin/env python
"""Stage 1 -- Fetch vvhA gene sequences for Vibrio vulnificus from NCBI.

Searches NCBI's nucleotide database for the vvhA gene, downloads the matching
records in FASTA format, and saves them to data/references/vvhA.fasta.

Run from the repo root:   python scripts/01_fetch.py
"""
from Bio import Entrez

# NCBI asks you to identify yourself so they can reach you if a query misbehaves.
Entrez.email = "dleos@islander.tamucc.edu"

# Search term.
#   Vibrio vulnificus[Organism] AND vvhA[Gene]  -> the vvhA gene in V. vulnificus
#   AND 500:2500[SLEN]  -> keep only gene-sized records (500-2500 bp).
# The length filter is important: without it, the search also returns whole-
# genome assemblies that merely contain vvhA. You cannot align a ~1.4 kb gene
# against a multi-megabase genome, so we exclude them here.
search_term = "Vibrio vulnificus[Organism] AND vvhA[Gene] AND 500:2500[SLEN]"
out_path = "data/references/vvhA.fasta"

# 1. Search NCBI for the matching record IDs.
handle = Entrez.esearch(db="nuccore", term=search_term, retmax=500)
record = Entrez.read(handle)
handle.close()
id_list = record["IdList"]
print(f"Found {record['Count']} gene-sized vvhA records; downloading {len(id_list)}.")

# 2. Download those records as FASTA text.
handle = Entrez.efetch(db="nuccore", rettype="fasta", retmode="text", id=id_list)
fasta_text = handle.read()
handle.close()

# 3. Save to the references folder.
with open(out_path, "w") as out:
    out.write(fasta_text)
print(f"Saved {len(id_list)} sequences to {out_path}")
