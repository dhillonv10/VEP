#!/usr/bin/env python3
"""Build the --custom test sources under testdata/custom/ from the chr21
inputs: a synthetic VCF (overlap/exact/multi-allelic/SV/FILTER cases), its
chr-prefixed twin, a ClinVar subset, BED files and a bigWig.

Usage: make_custom_testdata.py TESTDATA_DIR   (needs bgzip and tabix on PATH,
and the pyBigWig module for the bigWig file)
"""
import os
import random
import subprocess
import sys

td = sys.argv[1]
out = os.path.join(td, "custom")
os.makedirs(out, exist_ok=True)
rnd = random.Random(21)


def records(path):
    for l in open(path):
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        yield f


def bgzip_tabix(path, preset):
    subprocess.check_call(["bgzip", "-f", path])
    subprocess.check_call(["tabix", "-f", "-p", preset, path + ".gz"])


BASES = "ACGT"


def other_base(b):
    return rnd.choice([x for x in BASES if x != b.upper()] or ["A"])


# ---------------------------------------------------------------- synthetic VCF
inp = list(records(os.path.join(td, "mixed21.vcf")))
sv = list(records(os.path.join(td, "sv21.vcf")))
rows = []
n = 0
for f in inp:
    chrom, pos, _id, ref, alt = f[0], int(f[1]), f[2], f[3], f[4]
    if alt.startswith("<") or "[" in alt or "]" in alt:
        continue
    n += 1
    k = n % 9
    alts = alt.split(",")
    info = []
    if k == 0:
        continue
    if k in (1, 2, 3):
        # same allele(s), one value per ALT
        info.append("AF=" + ",".join("%.3g" % rnd.random() for _ in alts))
        info.append("DP=%d" % rnd.randint(1, 500))
    elif k == 4:
        # an extra ALT before the input's, Number=R style values
        extra = other_base(ref[0]) + ref[1:] if len(ref) > 0 else "A"
        if extra in alts or extra == ref:
            extra = ref + "T"
        alts = [extra] + alts
        info.append("AF=" + ",".join("%.2f" % rnd.random() for _ in alts))
        info.append("RV=" + ",".join(str(rnd.randint(0, 9)) for _ in range(len(alts) + 1)))
        info.append("FLAG")
    elif k == 5:
        # a different allele at the same position
        alts = [other_base(ref[0]) + ref[1:]] if len(ref) == 1 else [ref[0]]
        info.append("AF=0.5")
        info.append("DP=7")
    elif k == 6:
        # left-padded / shifted representation of the same indel
        if len(ref) != len(alts[0]) and pos > 2:
            pad = "N"
            ref, alts = pad + ref, [pad + a for a in alts]
            pos -= 1
        info.append("AF=0.25")
        info.append("STR=a,b")
    elif k == 7:
        # a nearby record that only overlaps by window
        pos += rnd.randint(1, 3)
        ref = rnd.choice(BASES)
        alts = [other_base(ref)]
        info.append("DP=3")
    elif k == 8:
        info.append("AF=" + ",".join("%.3g" % rnd.random() for _ in alts))
        info.append("FLAG")
    filt = rnd.choice([".", "PASS", "q10", "q10;s50"])
    rid = "." if n % 11 == 0 else ("COSV%d" % (n // 2) if n % 13 == 0 else "cv%d" % n)
    rows.append([chrom, pos, rid, ref, ",".join(alts), rnd.choice([".", "50", "12.5"]), filt, ";".join(info) or "."])
# SV records over parts of the SV input and the small variants
for i, f in enumerate(sv):
    if i % 3:
        continue
    pos = int(f[1]) + rnd.randint(-50, 50)
    ln = rnd.randint(50, 3000)
    t = rnd.choice(["DEL", "DUP", "CNV"])
    rows.append(["21", pos, "sv%d" % i, "N", "<%s>" % t, ".", "PASS", "SVTYPE=%s;END=%d;DP=%d" % (t, pos + ln, rnd.randint(1, 50))])
rows.sort(key=lambda r: (r[0], int(r[1])))
hdr = [
    "##fileformat=VCFv4.2",
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
    '##INFO=<ID=RV,Number=R,Type=Integer,Description="Values per allele including REF">',
    '##INFO=<ID=FLAG,Number=0,Type=Flag,Description="A flag">',
    '##INFO=<ID=STR,Number=.,Type=String,Description="Strings">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##FILTER=<ID=q10,Description="Quality below 10">',
    "##contig=<ID=21>",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
]
for name, prefix in (("synth.vcf", ""), ("synth_chr.vcf", "chr")):
    p = os.path.join(out, name)
    with open(p, "w") as fh:
        fh.write("\n".join(h.replace("ID=21>", "ID=%s21>" % prefix) for h in hdr) + "\n")
        for r in rows:
            fh.write("\t".join([prefix + r[0]] + [str(x) for x in r[1:]]) + "\n")
    bgzip_tabix(p, "vcf")

# ---------------------------------------------------------------- ClinVar subset
cv = list(records(os.path.join(td, "clinvar21.vcf")))
cvh = [l.rstrip("\n") for l in open(os.path.join(td, "clinvar21.vcf")) if l.startswith("#")]
p = os.path.join(out, "clinvar21.vcf")
with open(p, "w") as fh:
    fh.write("\n".join(cvh) + "\n")
    for f in cv:
        fh.write("\t".join(f) + "\n")
bgzip_tabix(p, "vcf")
# an input that hits ClinVar: every 20th record, INFO stripped
with open(os.path.join(out, "clinvar_input.vcf"), "w") as fh:
    fh.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for i, f in enumerate(cv):
        if i % 20 == 0 and not f[4].startswith("<") and f[4] != ".":
            fh.write("\t".join(f[:5] + [".", ".", "."]) + "\n")

# ---------------------------------------------------------------- BED files
pts = sorted({int(f[1]) for f in inp})
lo, hi = pts[0] - 1000, pts[-1] + 1000
beds = []
for i in range(4000):
    if i % 2:
        c = rnd.choice(pts) + rnd.randint(-30, 30)
    else:
        c = rnd.randint(lo, hi)
    ln = rnd.choice([1, 1, 2, 5, 20, 100, 500, 3000])
    s = max(0, c - rnd.randint(0, ln))
    beds.append((s, s + ln, i))
beds.sort()
p = os.path.join(out, "regions.bed")
with open(p, "w") as fh:
    for s, e, i in beds:
        score = "." if i % 7 == 0 else str(rnd.randint(0, 1000))
        name = "." if i % 23 == 0 else "reg%d" % i
        fh.write("21\t%d\t%d\t%s\t%s\t%s\n" % (s, e, name, score, rnd.choice("+-.")))
bgzip_tabix(p, "bed")
p = os.path.join(out, "regions3_chr.bed")
with open(p, "w") as fh:
    for s, e, i in beds[::3]:
        fh.write("chr21\t%d\t%d\n" % (s, e))
bgzip_tabix(p, "bed")

# ---------------------------------------------------------------- bigWig
try:
    import pyBigWig
except ImportError:
    sys.exit("pyBigWig is needed for the bigWig test file (pip install pyBigWig)")
bw = pyBigWig.open(os.path.join(out, "score.bw"), "w")
bw.addHeader([("21", 46709983)])
starts, ends, vals = [], [], []
cur = lo
while cur < hi:
    gap = rnd.choice([0, 0, 0, 1, 5, 40])
    s = cur + gap
    e = s + rnd.choice([1, 1, 1, 2, 3, 10, 50])
    starts.append(s)
    ends.append(e)
    vals.append(round(rnd.uniform(-5, 10), rnd.choice([0, 1, 3, 6])))
    cur = e
bw.addEntries(["21"] * len(starts), starts, ends=ends, values=vals)
bw.close()
print("custom test data in", out)
