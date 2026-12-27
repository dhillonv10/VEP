#!/usr/bin/env python3
"""Genotype VCF collections for the LD plugin configs: yeast SGRP samples
(the population and samples of the variation database) with synthetic
genotypes in haplotype blocks at known variant positions of chromosomes I
and II, a vcf_config.json naming them (read through
ENSEMBL_VARIATION_VCF_CONFIG_FILE), and an input VCF at those variants.

  make_ld_testdata.py VARIATION_SQLITE TESTDATA_DIR BGZIP TABIX
"""
import json
import os
import random
import sqlite3
import subprocess
import sys

db, out, bgzip, tabix = sys.argv[1:5]
c = sqlite3.connect(db)
d = os.path.join(out, "yeast", "ld")
os.makedirs(d, exist_ok=True)
random.seed(11)
samples = [r[0] for r in c.execute("SELECT name FROM sample ORDER BY sample_id")]
failed = {r[0] for r in c.execute("SELECT variation_id FROM failed_variation")}


def variants(sr, lo, hi, step):
    rows = c.execute(
        "SELECT variation_id, variation_name, seq_region_start, seq_region_end, allele_string FROM variation_feature "
        "WHERE seq_region_id = ? AND seq_region_start BETWEEN ? AND ? AND somatic = 0 ORDER BY seq_region_start, variation_feature_id",
        (sr, lo, hi)).fetchall()
    out, last = [], -10**9
    for vid, name, s, e, al in rows:
        if vid in failed or s - last < step:
            continue
        a = al.split("/")
        if len(a) != 2 or "-" in a or any(not x.isalpha() for x in a):
            continue
        out.append((name, s, e, a[0], a[1]))
        last = s
    return out


chroms = {"I": variants(33, 1, 230218, 180), "II": variants(28, 1, 160000, 260)}


def genotypes(vs):
    """Haplotype blocks: each sample's two haplotypes copy one of three
    founders per block, with some noise; a few odd sites."""
    rows = []
    block, founders, hap = 0, None, None
    for i, (name, s, e, r, a) in enumerate(vs):
        if i % 15 == 0:
            founders = [[random.random() < 0.5 for _ in range(15)] for _ in range(3)]
            hap = [(random.randrange(3), random.randrange(3)) for _ in samples]
        k = i % 15
        gts = []
        for j, (h1, h2) in enumerate(hap):
            al = [int(founders[h1][k] ^ (random.random() < 0.03)), int(founders[h2][k] ^ (random.random() < 0.03))]
            sep = "|" if j % 2 else "/"
            g = f"{al[0]}{sep}{al[1]}"
            if random.random() < 0.03:
                g = "./."
            gts.append(g)
        kind = i % 97
        if kind == 13:
            gts = ["0/0"] * len(samples)  # no ALT: skipped
        elif kind == 29:
            gts[3] = "2/0"  # ALT2 in one sample: that sample skipped
            a = a + ",N"
        elif kind == 41:
            gts = [g.split("/")[0].split("|")[0] for g in gts]  # haploid: skipped
        rows.append((name, s, r, a, gts))
    return rows


def write_vcf(path, chrom, rows, ids, sample_names):
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##contig=<ID={chrom}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_names) + "\n")
        for n, (name, s, r, a, gts) in enumerate(rows):
            vid = ids(name, n)
            f.write(f"{chrom}\t{s}\t{vid}\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(gts) + "\n")
    subprocess.run([bgzip, "-f", path], check=True)
    subprocess.run([tabix, "-f", "-p", "vcf", path + ".gz"], check=True)


all_rows = {}
for chrom, vs in chroms.items():
    rows = genotypes(vs)
    all_rows[chrom] = rows
    # collection A: IDs not used (names from the database by position)
    write_vcf(os.path.join(d, f"sgrp_{chrom}.vcf.gz")[:-3], chrom, rows, lambda name, n: ".", samples)
# collection B (strict names): chromosome I, different noise, IDs from the
# file (some with a second ID after ';')
rows_b = []
for name, s, r, a, gts in all_rows["I"]:
    g2 = [g if random.random() > 0.1 else "0/1" for g in gts] if len(gts[0]) == 3 else gts
    rows_b.append((name, s, r, a, g2))
write_vcf(os.path.join(d, "strict_I.vcf"), "I", rows_b, lambda name, n: f"{name};alias{n}" if n % 7 == 0 else name, samples)

sample_pops = {s: (["SGRP"] if i < 30 else ["LOCALPOP"]) for i, s in enumerate(samples)}
config = {"collections": [
    {"id": "yeast_sgrp", "description": "SGRP genotypes", "species": "saccharomyces_cerevisiae", "assembly": "R64-1-1",
     "type": "local", "strict_name_match": 0, "filename_template": "yeast/ld/sgrp_###CHR###.vcf.gz", "chromosomes": ["I", "II"]},
    {"id": "yeast_sgrp_strict", "description": "SGRP genotypes, named", "species": "saccharomyces_cerevisiae", "assembly": "R64-1-1",
     "type": "remote", "strict_name_match": 1, "filename_template": "http://127.0.0.1:18766/yeast/ld/strict_###CHR###.vcf.gz", "chromosomes": ["I"],
     "sample_populations": sample_pops},
    {"id": "yeast_cfgpop", "description": "a population of the config alone", "species": "saccharomyces_cerevisiae", "assembly": "R64-1-1",
     "type": "local", "filename_template": "yeast/ld/sgrp_###CHR###.vcf.gz", "chromosomes": ["II"],
     "populations": {"9001": {"name": "CFGPOP"}}},
    {"id": "yeast_other_assembly", "species": "saccharomyces_cerevisiae", "assembly": "R63", "type": "local",
     "filename_template": "yeast/ld/sgrp_###CHR###.vcf.gz", "populations": {"9002": "OLDASM"}},
    {"id": "fly", "species": "drosophila_melanogaster", "assembly": "BDGP6", "type": "local",
     "filename_template": "yeast/ld/sgrp_###CHR###.vcf.gz", "populations": {"9003": "FLY"}},
    {"id": "yeast_annotation", "species": "saccharomyces_cerevisiae", "assembly": "R64-1-1", "type": "local",
     "annotation_type": "gerp", "filename_template": "yeast/ld/none.bw"},
]}
with open(os.path.join(d, "vcf_config.json"), "w") as f:
    json.dump(config, f, indent=1)

# input: known variants (their ALT, or another base), and positions not in
# the database
with open(os.path.join(out, "yeast", "ld_input.vcf"), "w") as f:
    f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for chrom in ("I", "II"):
        for n, (name, s, r, a, gts) in enumerate(all_rows[chrom]):
            if n % 4:
                continue
            alt = a.split(",")[0]
            if n % 36 == 0:
                alt = [b for b in "ACGT" if b not in (r, alt)][0]
            f.write(f"{chrom}\t{s}\t.\t{r}\t{alt}\t.\t.\t.\n")
            if n % 20 == 0:
                f.write(f"{chrom}\t{s + 1}\t.\tN\tA\t.\t.\t.\n".replace("\tN\t", "\tA\t").replace("\tA\t.\t.", "\tC\t.\t."))
print(len(chroms["I"]), len(chroms["II"]))
