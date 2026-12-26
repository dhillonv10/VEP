#!/usr/bin/env python3
"""Paralogues plugin test data: a paralogue annotation file in the layout
the plugin writes from Ensembl Compara (one row per reference protein and
paralogue, with CIGAR lines), with seeded random alignments between chr21
proteins of the human test cache, and an input VCF of chr21 variants.

Usage: PATH=$E:$PATH python3 scripts/make_paralogues_testdata.py testdata
(bgzip and tabix must be on PATH). scripts/paralogue_translations.txt lists
the cache's translations (examples/cache_translations.rs): protein,
transcript, chr, coding start, coding end, strand, peptide length."""
import os
import random
import subprocess
import sys

root = sys.argv[1] if len(sys.argv) > 1 else "testdata"
out = os.path.join(root, "plugins", "paralogues")
os.makedirs(out, exist_ok=True)
here = os.path.dirname(os.path.abspath(__file__))
rnd = random.Random(115)
tl = [l.rstrip("\n").split("\t") for l in open(os.path.join(here, "paralogue_translations.txt")) if l.strip()]
tl = [t for t in tl if int(t[6]) >= 20]


def cigar(cols):
    """Run-length CIGAR of a column list of M/D, with Compara's bare
    letters for runs of one."""
    out, prev, n = [], None, 0
    for c in cols + [None]:
        if c == prev:
            n += 1
            continue
        if prev is not None:
            out.append((str(n) if n > 1 else "") + prev)
        prev, n = c, 1
    return "".join(out)


def align(la, lb):
    """A random global alignment of residue counts la and lb: the CIGAR of
    each side (M residue, D gap) over the same columns."""
    a, b = [], []
    i = j = 0
    while i < la or j < lb:
        r = rnd.random()
        if i < la and j < lb and r < 0.86:
            a.append("M"); b.append("M"); i += 1; j += 1
        elif i < la and (j >= lb or r < 0.93):
            k = min(la - i, rnd.choice([1, 1, 2, 3, 7]))
            a += ["M"] * k; b += ["D"] * k; i += k
        else:
            k = min(lb - j, rnd.choice([1, 1, 2, 4]))
            a += ["D"] * k; b += ["M"] * k; j += k
    return cigar(a), cigar(b)


def pct():
    return rnd.choice(["%.4f" % rnd.uniform(5, 100), "%.2f" % rnd.uniform(5, 100), "100", "0", "50"])


rows = []
hid = 1000
for t in tl:
    if rnd.random() < 0.25:
        continue
    for _ in range(rnd.choice([1, 1, 2, 3])):
        q = rnd.choice(tl)
        if q[0] == t[0]:
            continue
        hid += 1
        ca, cb = align(int(t[6]), int(q[6]))
        rows.append([str(hid), t[2], t[3], t[4], t[5], t[0], "1", pct(), pct(), pct(), ca,
                     q[2], q[3], q[4], q[5], q[0], "1", cb])
rows.sort(key=lambda r: (r[1], int(r[2]), int(r[3])))
hdr = ["homology_id", "chr", "start", "end", "strand", "stable_id", "version", "perc_cov", "perc_id", "perc_pos",
       "cigar_line", "paralogue_chr", "paralogue_start", "paralogue_end", "paralogue_strand", "paralogue_stable_id",
       "paralogue_version", "paralogue_cigar_line"]


def write(name, rs):
    p = os.path.join(out, name)
    with open(p, "w") as fh:
        fh.write("#" + "\t".join(hdr) + "\n")
        for r in rs:
            fh.write("\t".join(r) + "\n")
    subprocess.check_call(["bgzip", "-f", p])
    subprocess.check_call(["tabix", "-f", "-s2", "-b3", "-e4", p + ".gz"])


write("paralogues.tsv", rows)
# the default file name, for dir=
write("Paralogues.pm_homo_sapiens_115_GRCh38.tsv", rows[: len(rows) // 3])
# a paralogue the cache does not hold, and a CIGAR with an insertion
bad = [list(r) for r in rows[:40]]
bad[5][15] = "ENSP00000999999"; bad[5][11] = "1"
bad[9][17] = bad[9][17].replace("M", "I", 1)
write("paralogues_bad.tsv", bad)

# input: SNVs and short indels inside the coding regions of the proteins
with open(os.path.join(root, "clinvar21.vcf")) as fh:
    cv = [l for l in fh if not l.startswith("#")]
with open(os.path.join(out, "input.vcf"), "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for i, l in enumerate(cv):
        if i % 9 == 0:
            f = l.split("\t")
            fh.write("\t".join(f[:5] + [".", ".", "."]) + "\n")
with open(os.path.join(out, "small.vcf"), "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for i, l in enumerate(cv):
        if i % 97 == 0:
            f = l.split("\t")
            fh.write("\t".join(f[:5] + [".", ".", "."]) + "\n")

# a ClinVar-style VCF of chr21 (bgzipped) for vcf=
p = os.path.join(out, "clinvar21.vcf")
with open(p, "w") as fh, open(os.path.join(root, "clinvar21.vcf")) as src:
    for l in src:
        fh.write(l)
subprocess.check_call(["bgzip", "-f", p])
subprocess.check_call(["tabix", "-f", "-p", "vcf", p + ".gz"])
print("paralogue rows:", len(rows))
