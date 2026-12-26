#!/usr/bin/env python3
"""Input for the web-service plugins (GeneBe, LOVD): ClinVar variants in
and around APP, which LOVD and GeneBe both know.
Usage: python3 scripts/make_rest_testdata.py testdata"""
import os
import sys

root = sys.argv[1] if len(sys.argv) > 1 else "testdata"
out = os.path.join(root, "plugins", "rest")
os.makedirs(out, exist_ok=True)
n = 0
with open(os.path.join(root, "clinvar21.vcf")) as src, open(os.path.join(out, "app.vcf"), "w") as fh:
    for l in src:
        if l.startswith("#"):
            fh.write(l)
            continue
        f = l.split("\t")
        if 25880000 < int(f[1]) < 26180000:
            n += 1
            if n <= 5 or n % 40 == 0:
                fh.write("\t".join(f[:8]).rstrip("\n") + "\n")
