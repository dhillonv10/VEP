#!/usr/bin/env python3
"""Build a pre-tabix ("legacy") copy of the yeast cache for vep_convert_cache
tests: each chromosome's all_vars.gz is split back into 1 Mb N-M_var.gz
files in the old space-separated layout (empty fields for '.'), lines
shuffled within a file, and info.txt loses `chr` and var_type.

usage: make_convert_testdata.py SRC_VERSION_DIR DEST_VERSION_DIR"""
import gzip, os, random, shutil, sys

src, dst = sys.argv[1], sys.argv[2]
shutil.rmtree(dst, ignore_errors=True)
shutil.copytree(src, dst, ignore=shutil.ignore_patterns("all_vars.gz*", "*.sereal"))
rnd = random.Random(7)
for chr_ in sorted(os.listdir(src)):
    p = os.path.join(src, chr_, "all_vars.gz")
    if not os.path.exists(p):
        continue
    regions = {}
    with gzip.open(p, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")[1:]
            pos = int(f[3])
            key = (pos - 1) // 1000000
            # the old format: blank for missing values; a few rows keep "."
            row = " ".join("" if v == "." and rnd.random() < 0.9 else v for v in f)
            regions.setdefault(key, []).append(row)
    for key, rows in regions.items():
        rnd.shuffle(rows)
        out = os.path.join(dst, chr_, "%d-%d_var.gz" % (key * 1000000 + 1, (key + 1) * 1000000))
        with gzip.open(out, "wt") as fh:
            fh.write("".join(r + "\n" for r in rows))
info = os.path.join(dst, "info.txt")
lines = []
for l in open(info):
    if l.startswith("var_type"):
        continue
    if l.startswith("variation_cols"):
        l = l.replace("\tchr,", "\t")
    lines.append(l)
open(info, "w").write("".join(lines))
