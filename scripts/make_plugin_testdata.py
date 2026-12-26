#!/usr/bin/env python3
"""Synthetic data files for plugin parity tests, under testdata/plugins/.
Each file has the layout its VEP plugin reads, with made-up scores at the
positions of testdata/mixed21.vcf and sv21.vcf.

Usage: make_plugin_testdata.py TESTDATA_DIR   (needs bgzip and tabix on PATH)
"""
import os
import random
import subprocess
import sys

td = sys.argv[1]
out = os.path.join(td, "plugins")
os.makedirs(out, exist_ok=True)
rnd = random.Random(115)


def records(path):
    for l in open(path):
        if not l.startswith("#"):
            yield l.rstrip("\n").split("\t")


def fasta(path):
    seq = []
    for l in open(path):
        if not l.startswith(">"):
            seq.append(l.strip())
    return "".join(seq)


chr21 = fasta(os.path.join(td, "chr21.fa"))
inp = list(records(os.path.join(td, "mixed21.vcf")))
sv = list(records(os.path.join(td, "sv21.vcf")))


def bgzip_tabix(path, *args):
    subprocess.check_call(["bgzip", "-f", path])
    subprocess.check_call(["tabix", "-f"] + list(args) + [path + ".gz"])


# ------------------------------------------------------------------ CADD
rows = []
for f in inp:
    pos, ref, alts = int(f[1]), f[3], f[4].split(",")
    if any(a.startswith("<") or "[" in a or "]" in a for a in alts):
        continue
    if len(ref) == 1 and all(len(a) == 1 for a in alts):
        # every SNV at the site, as the whole-genome file has them
        b = chr21[pos - 1].upper()
        for a in "ACGT":
            if a != b and rnd.random() < 0.9:
                rows.append((pos, b, a))
    else:
        for a in alts:
            if rnd.random() < 0.8:
                rows.append((pos, ref, a))
rows = sorted(set(rows))
p = os.path.join(out, "cadd.tsv")
with open(p, "w") as fh:
    fh.write("## CADD GRCh38-v1.7 (c) University of Washington, Hudson-Alpha Institute for Biotechnology and Berlin Institute of Health at Charite - Universitatsmedizin Berlin 2013-2023. All rights reserved.\n")
    fh.write("#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n")
    for pos, r, a in rows:
        raw = rnd.uniform(-3, 8)
        fh.write("21\t%d\t%s\t%s\t%.6f\t%.3f\n" % (pos, r, a, raw, max(0.0, raw * 4.2 + 3)))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# CADD-SV style file
p = os.path.join(out, "cadd_sv.tsv")
with open(p, "w") as fh:
    fh.write("## CADD-SV GRCh38 v1.1\n")
    fh.write("#Chrom\tStart\tEnd\tType\tCADD-SV_Raw-score\tCADD-SV_PHRED-score\n")
    srows = []
    for f in sv:
        info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
        t = info.get("SVTYPE", "")
        if t in ("DEL", "DUP", "INS") and "END" in info:
            srows.append((int(f[1]), int(info["END"]), t))
    for s, e, t in sorted(set(srows)):
        fh.write("21\t%d\t%d\t%s\t%.4f\t%.3f\n" % (s, e, t, rnd.uniform(-1, 3), rnd.uniform(0, 40)))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "3")

# ------------------------------------------------------------- ancestral
# an ancestor FASTA: chr21 with soft-masked and unknown ('.', N) bases
anc = list(chr21)
for i in range(0, len(anc), 7):
    anc[i] = anc[i].lower()
for i in range(0, len(anc), 11):
    anc[i] = "." if rnd.random() < 0.5 else "N"
anc = "".join(anc)
p = os.path.join(out, "ancestor.fa")
with open(p, "w") as fh:
    fh.write(">21\n")
    for i in range(0, len(anc), 60):
        fh.write(anc[i:i + 60] + "\n")
subprocess.call(["samtools", "faidx", p])

print("plugin test data in", out)
