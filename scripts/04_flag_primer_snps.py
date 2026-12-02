#!/usr/bin/env python
"""Stage 4 -- Flag SNPs that fall inside the vvhA primer binding sites.

1. Find where each primer binds on the reference strain (OQ721862.1, 2023).
2. Convert those positions to alignment columns.
3. For every strain, count mismatches against each primer site.
   A strain with mismatches is a possible primer-failure risk (Hypothesis 1).
4. List which SNPs from Stage 3 sit inside a primer site.

INPUT:  results/vvhA_aligned.fasta, results/snps.csv, data/primers/vvhA_primers.tsv
OUTPUT: results/primer_site_snps.csv       (SNPs inside primer sites)
        results/primer_mismatch_by_strain.csv (mismatches per strain, per primer)
Run from the repo root:  python scripts/04_flag_primer_snps.py
"""
import csv
from Bio import SeqIO
from Bio.Seq import Seq

REFERENCE_ID = "OQ721862.1"   # recent (2023) record that carries both primer sites

# --- load data ---------------------------------------------------------------
aln = {r.id: str(r.seq).upper() for r in SeqIO.parse("results/vvhA_aligned.fasta", "fasta")}
with open("data/primers/vvhA_primers.tsv") as f:
    primers = list(csv.DictReader(f, delimiter="\t"))
with open("results/snps.csv") as f:
    snps = list(csv.DictReader(f))

ref_aln = aln[REFERENCE_ID]
# map each base of the ungapped reference to its alignment column
ref_cols = [j for j, c in enumerate(ref_aln) if c not in "-."]
ref_seq = "".join(ref_aln[j] for j in ref_cols)

# --- locate each primer on the reference, then in the alignment ---------------
sites = []
for p in primers:
    target = p["sequence"]
    if p["orientation"] == "reverse":            # reverse primer binds the other strand
        target = str(Seq(target).reverse_complement())
    start = ref_seq.find(target)
    if start < 0:
        raise SystemExit(f"{p['name']} not found in reference {REFERENCE_ID}")
    cols = ref_cols[start:start + len(target)]    # alignment columns of the binding site
    sites.append({"name": p["name"], "target": target, "cols": cols,
                  "orientation": p["orientation"]})
    print(f"{p['name']}: alignment columns {cols[0]+1}-{cols[-1]+1}")

# --- per-strain mismatch count at each primer site ----------------------------
rows = []
for sid, s in aln.items():
    row = {"strain": sid}
    for site in sites:
        site_bases = [s[j] for j in site["cols"]]
        if sum(b in "ACGT" for b in site_bases) < len(site_bases) * 0.9:
            row[site["name"]] = "no data"        # strain doesn't cover this site
        else:
            row[site["name"]] = sum(1 for b, t in zip(site_bases, site["target"])
                                    if b in "ACGT" and b != t)
    rows.append(row)

with open("results/primer_mismatch_by_strain.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["strain"] + [s["name"] for s in sites])
    w.writeheader(); w.writerows(rows)

# --- which Stage-3 SNPs fall inside a primer site -----------------------------
flagged = []
for snp in snps:
    col = int(snp["alignment_column"]) - 1
    for site in sites:
        if col in site["cols"]:
            k = site["cols"].index(col) + 1          # 1 = leftmost base of the site
            n = len(site["cols"])
            # A primer is extended from its 3' end, so mismatches there matter most.
            # Forward primer: 3' end is the right edge. Reverse primer: the left edge.
            from_3prime = n - k + 1 if site["orientation"] == "forward" else k
            flagged.append({**snp, "primer": site["name"],
                            "bases_from_3prime_end": from_3prime})

with open("results/primer_site_snps.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(snps[0].keys()) + ["primer", "bases_from_3prime_end"])
    w.writeheader(); w.writerows(flagged)

# --- summary -----------------------------------------------------------------
for site in sites:
    vals = [r[site["name"]] for r in rows]
    covered = [v for v in vals if v != "no data"]
    risky = [v for v in covered if v > 0]
    print(f"{site['name']}: {len(covered)} strains cover the site, "
          f"{len(risky)} carry >=1 mismatch")
print(f"SNPs from Stage 3 inside a primer site: {len(flagged)}")
print("Wrote results/primer_site_snps.csv and results/primer_mismatch_by_strain.csv")
