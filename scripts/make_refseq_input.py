#!/usr/bin/env python3
"""Inputs for the synthetic otherfeatures (RefSeq) database of
scripts/otherfeatures_fixture.sql: yeast/refseqfix.vcf (random SNVs and
indels over the RefSeq genes of chromosome I to 62 kb and II to 6 kb) and
yeast/refseq_hgvs.txt (HGVS on NM_/XM_ accessions, rna- ids, core ids, a
gene symbol, NP_ proteins, a wrong reference base and an unknown
accession). Arguments: genome FASTA, output dir."""
import os
import random
import sys

fasta, out = sys.argv[1:3]
seqs, name = {}, None
for l in open(fasta):
    if l.startswith(">"):
        name = l[1:].split()[0]
        seqs[name] = []
    elif name in ("I", "II"):
        seqs[name].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items() if k in ("I", "II")}
random.seed(7)
rows = []
for c, hi, n in (("I", 62000, 260), ("II", 6000, 40)):
    for _ in range(n):
        p = random.randint(2, hi)
        r = seqs[c][p - 1]
        k = random.random()
        if k < 0.7:
            rows.append((c, p, r, random.choice([b for b in "ACGT" if b != r])))
        elif k < 0.85:
            ln = random.randint(1, 6)
            rows.append((c, p, seqs[c][p - 1:p + ln], r))
        else:
            rows.append((c, p, r, r + "".join(random.choice("ACGT") for _ in range(random.randint(1, 4)))))
rows = sorted(set(rows), key=lambda x: (x[0] != "I", x[1]))
os.makedirs(os.path.join(out, "yeast"), exist_ok=True)
with open(os.path.join(out, "yeast/refseqfix.vcf"), "w") as f:
    f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for i, (c, p, r, a) in enumerate(rows):
        f.write(f"{c}\t{p}\trs_fx{i}\t{r}\t{a}\t.\t.\t.\n")
HGVS = """NM_000034694.1:c.363G>C
NM_000034694.1:c.267_269dup
NM_000034694.1:c.55T>C
NM_000032108.1:c.1623_1624dup
NM_000032108.1:c.1452_1455del
NM_000032108.1:c.1296A>C
NM_000032108.1:c.1278G>T
NM_000032108.1:c.1045C>G
NM_000032108.1:c.901_902insA
NM_000032108.1:c.766T>A
NM_000032108.1:c.536_539del
NM_000030495.1:c.3969A>T
NM_000030495.1:c.3562A>C
NM_000030495.1:c.3319A>G
XM_000032805.1:c.2324G>C
XM_000032805.1:c.2194_2195dup
XM_000032805.1:c.2165T>C
YAL068C_mRNA:c.363G>C
YAL068C_mRNA:c.267_269dup
YAL068C_mRNA:c.55T>C
YAL067C_mRNA:c.1623_1624dup
SYM_YAL069W:c.10A>G
NM_999999999.1:c.10A>G
NM_000034694.1:c.363A>C
rna-YAL066W_mRNA:c.100A>G
NP_000032251.1:p.Ser19Pro
NP_000032251:p.Ser19Pro
NM_000034694.1:n.55T>C
YAL068C_mRNA:c.55T>C
"""
with open(os.path.join(out, "yeast/refseq_hgvs.txt"), "w") as f:
    f.write(HGVS)
