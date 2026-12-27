#!/usr/bin/env python3
"""yeast/regfix.vcf: variants over the synthetic regulation database of
scripts/funcgen_fixture.sql (motif features on both strands, informative
and uninformative positions, MNVs, indels, an N allele, motif-wide
deletions and structural variants). Arguments: genome FASTA, output dir."""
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
comp = {"A": "C", "C": "G", "G": "T", "T": "A"}
alt = lambda r: "".join(comp[b] for b in r)
rows = []
# every position of the + strand motif (9100-9107) and the - strand one
# (9200-9207), with the two flanking bases, all three alternates
for p in list(range(9099, 9109)) + list(range(9199, 9209)):
    r = ref("I", p)
    rows.append(("I", p, r, ",".join(b for b in "ACGT" if b != r)))
rows += [
    ("I", 9102, ref("I", 9102, 2), alt(ref("I", 9102, 2))),     # MNV, + strand
    ("I", 9204, ref("I", 9204, 2), alt(ref("I", 9204, 2))),     # MNV, - strand
    ("I", 9106, ref("I", 9106, 3), alt(ref("I", 9106, 3))),     # MNV past the motif end
    ("I", 9098, ref("I", 9098, 4), alt(ref("I", 9098, 4))),     # MNV across the motif start
    ("I", 9103, ref("I", 9103, 3), ref("I", 9103)),             # deletion inside
    ("I", 9104, ref("I", 9104), ref("I", 9104) + "GA"),         # insertion inside
    ("I", 9205, ref("I", 9205), ref("I", 9205) + "T"),          # insertion, - strand
    ("I", 9105, ref("I", 9105), "N"),                           # N allele
    ("I", 9298, ref("I", 9298, 10), ref("I", 9298)),            # deletes the whole M2 motif
    ("I", 9301, ref("I", 9301), alt(ref("I", 9301))),           # M2 motif
    ("I", 10103, ref("I", 10103), alt(ref("I", 10103))),        # motif outside any regulatory feature
    ("I", 2250, ref("I", 2250), alt(ref("I", 2250))),           # CTCF site
    ("I", 2099, ref("I", 2099, 303), ref("I", 2099)),           # deletes the CTCF site
    ("I", 9450, ref("I", 9450), alt(ref("I", 9450))),           # promoter and enhancer
    ("I", 12500, ref("I", 12500), alt(ref("I", 12500))),        # epigenetically modified region only
    ("I", 120103, ref("I", 120103), alt(ref("I", 120103))),     # old-build feature and its motif
    ("I", 30000, ref("I", 30000), alt(ref("I", 30000))),        # nothing regulatory
    ("II", 5002, ref("II", 5002), alt(ref("II", 5002))),        # II: open chromatin and a motif
]
rows.sort(key=lambda r: (r[0] != "I", r[1]))
os.makedirs(os.path.join(out, "yeast"), exist_ok=True)
with open(os.path.join(out, "yeast/regfix.vcf"), "w") as f:
    f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    i = 0
    for c, p, r, a in rows:
        f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n")
    sv = [("I", 9090, "sv_del_motifs", "<DEL>", "SVTYPE=DEL;END=9210"),
          ("I", 9290, "sv_dup_motif", "<DUP>", "SVTYPE=DUP;END=9310"),
          ("I", 9150, "sv_inv_part", "<INV>", "SVTYPE=INV;END=9203"),
          ("I", 9500, "sv_del_part", "<DEL>", "SVTYPE=DEL;END=9550")]
    for c, p, i, a, info in sv:
        f.write(f"{c}\t{p}\t{i}\t{ref(c, p)}\t{a}\t.\t.\t{info}\n")
