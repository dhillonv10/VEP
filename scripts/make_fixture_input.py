#!/usr/bin/env python3
"""Inputs for the variants scripts/db_fixture.sql adds to the yeast
variation database: a VCF over them (and structural variants overlapping
the fixture SVs), an ID list and a CAid list. Argument: the genome FASTA;
writes yeast/fixture.vcf, yeast/fixture_ids.txt, yeast/fixture_caid.txt
under the directory given second."""
import os
import sys

fasta, out = sys.argv[1:3]
seqs, name = {}, None
for l in open(fasta):
    if l.startswith(">"):
        name = l[1:].split()[0]
        seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}
ref = lambda c, p, n=1: seqs[c][p - 1:p - 1 + n]
alt = lambda r: "A" if r != "A" else "C"
rows = [
    ("I", 2283, ref("I", 2283), "C"),        # ClinVar pathogenic (allele C)
    ("I", 2283, ref("I", 2283), "T"),        # same site, other allele
    ("I", 8000, ref("I", 8000), alt(ref("I", 8000))),    # in YAL067C (phenotype not significant), in fsv1
    ("I", 10108, ref("I", 10108), "T"),      # two ClinVar records; YAL066W phenotype; in fsv1 and fsv2
    ("I", 10150, ref("I", 10150), alt(ref("I", 10150))),  # in fsv2's inner region
    ("I", 12503, ref("I", 12503), "T"),      # somatic clinical impact
    ("I", 12762, ref("I", 12762), "C"),      # synonym and second mapping on II
    ("II", 5000, ref("II", 5000), "C"),      # the second mapping
    ("I", 2250, ref("I", 2250), alt(ref("I", 2250))),     # in the evidence/failed/somatic SVs only, and fsv1
    ("I", 30000, ref("I", 30000), alt(ref("I", 30000))),  # no SV
]
os.makedirs(os.path.join(out, "yeast"), exist_ok=True)
with open(os.path.join(out, "yeast/fixture.vcf"), "w") as f:
    f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for c, p, r, a in rows:
        f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n")
    f.write(f"I\t2190\tsv_del\t{ref('I', 2190)}\t<DEL>\t.\t.\tSVTYPE=DEL;END=2210\n")
    f.write(f"I\t12590\tsv_dup\t{ref('I', 12590)}\t<DUP>\t.\t.\tSVTYPE=DUP;END=12700\n")
    f.write(f"I\t20000\tsv_none\t{ref('I', 20000)}\t<DEL>\t.\t.\tSVTYPE=DEL;END=20100\n")
with open(os.path.join(out, "yeast/fixture_ids.txt"), "w") as f:
    f.write("\n".join(["fixture_syn_819", "s01-12763", "s01-2283", "fsv1", "fsv2", "fssv3", "fsv4_failed", "fsv5_somatic", "no_such_sv"]) + "\n")
with open(os.path.join(out, "yeast/fixture_caid.txt"), "w") as f:
    f.write("\n".join(["CA90000001", "CA90000003", "CA90000002", "CA90000004", "CA99999999", "CA90000001"]) + "\n")
