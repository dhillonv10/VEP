#!/usr/bin/env python3
"""G2P plugin test data: panels in the three formats the plugin reads, a
genotyped chr21 input and a variant include list.

Usage: PATH=$E:$PATH python3 scripts/make_g2p_testdata.py testdata
(bgzip and tabix must be on PATH). The panel genes are chr21 protein-coding
genes of the human test cache (scripts/g2p_genes.txt: symbol, HGNC id,
Ensembl gene id); the input variants come from testdata/clinvar21.vcf."""
import os
import random
import subprocess
import sys

root = sys.argv[1] if len(sys.argv) > 1 else "testdata"
out = os.path.join(root, "plugins", "g2p")
os.makedirs(out, exist_ok=True)
here = os.path.dirname(os.path.abspath(__file__))
genes = [l.split() for l in open(os.path.join(here, "g2p_genes.txt")) if l.strip()]
rnd = random.Random(21)


def q(v):
    return '"%s"' % v.replace('"', '""') if ("," in v or '"' in v or rnd.random() < 0.3) else v


# ------------------------------------------------- G2P (2024 download format)
ars = ["biallelic_autosomal", "monoallelic_autosomal", "biallelic_autosomal", "monoallelic_X_hem", "mitochondrial",
       "biallelic_PAR", "monoallelic_autosomal", "hemizygous_biallelic", "monoallelic_PAR", "biallelic_autosomal"]
confs = ["definitive", "strong", "moderate", "limited", "definitive", "both RD and IF", "possible", "probable", "strong", "definitive"]
cons = ["absent gene product", "altered gene product structure", "absent gene product; altered gene product structure",
        "decreased gene product level", "increased gene product level", "altered gene product level", "", "uncertain",
        "absent gene product;altered gene product level"]
hdr = ["g2p id", "gene symbol", "gene mim", "hgnc id", "previous gene symbols", "disease name", "disease mim", "disease MONDO",
       "allelic requirement", "cross cutting modifier", "confidence", "variant consequence", "variant types",
       "molecular mechanism", "molecular mechanism categorisation", "molecular mechanism evidence", "phenotypes",
       "publications", "panel", "comments", "date of last review"]
rows = []
for i, (sym, hgnc, ens) in enumerate(genes):
    if i % 7 == 6:
        continue  # not on the panel
    num = hgnc.split(":")[1]
    prev = ""
    if i % 11 == 3:
        prev = "%sOLD; %s-AS" % (sym, sym)
    gsym = sym
    if i % 23 == 5:
        # listed under a newer name, the cache's symbol as the previous one
        gsym, prev = sym + "NEW", sym
    hid = num if i % 31 != 9 else "HGNC:" + num
    rows.append(["G2P%05d" % i, gsym, str(600000 + i), hid, prev, "%s-related disorder, type %d" % (sym, i % 3),
                 str(610000 + i), "MONDO:%07d" % i, ars[i % len(ars)], "", confs[i % len(confs)], cons[i % len(cons)],
                 "missense_variant; frameshift_variant", "loss of function", "inferred", "", "HP:0001249;HP:0000252",
                 "12345678", "DD;Eye", "", "2024-01-%02d" % (1 + i % 28)])
    if i % 5 == 2:
        # a second disease for the gene, with another allelic requirement
        rows.append(["G2P%05dB" % i, gsym, str(600000 + i), hid, prev, "%s syndrome" % sym, "", "",
                     ars[(i + 1) % len(ars)], "typically de novo", confs[(i + 3) % len(confs)], cons[(i + 2) % len(cons)],
                     "", "", "", "", "", "", "DD", "", "2023-06-01"])
with open(os.path.join(out, "g2p.csv"), "w") as fh:
    fh.write(",".join(hdr) + "\n")
    for r in rows:
        fh.write(",".join(q(x) for x in r) + "\n")

# ------------------------------------------------- legacy DDG2P format
lhdr = ["gene symbol", "gene mim", "disease name", "disease mim", "DDD category", "allelic requirement", "mutation consequence",
        "phenotypes", "organ specificity list", "pmids", "panel", "prev symbols", "hgnc id", "gene disease pair entry date",
        "confidence value flag"]
lcat = ["confirmed", "probable", "both RD and IF", "possible", "confirmed", "probable", "confirmed"]
lar = ["biallelic", "monoallelic", "biallelic", "hemizygous", "x-linked dominant", "monoallelic", "imprinted", "biallelic"]
with open(os.path.join(out, "g2p_legacy.csv"), "w") as fh:
    fh.write(",".join('"%s"' % h for h in lhdr) + "\n")
    for i, (sym, hgnc, ens) in enumerate(genes):
        if i % 4 == 1:
            continue
        flag = "" if i % 9 else "requires clinical review"
        prev = "" if i % 6 else "%sP1;%sP2" % (sym, sym)
        fh.write(",".join(q(x) for x in [sym, str(600000 + i), "%s DISORDER" % sym, "", lcat[i % len(lcat)], lar[i % len(lar)],
                                          "loss of function", "HP:0001249", "Brain/Cognition", "", "DD", prev,
                                          hgnc.split(":")[1], "2015-07-22 16:14:07", flag]) + "\n")

# ------------------------------------------------- PanelApp TSV
moi = ["BIALLELIC, autosomal or pseudoautosomal", "MONOALLELIC, autosomal or pseudoautosomal, imprinted status unknown",
       "BOTH monoallelic and biallelic, autosomal or pseudoautosomal",
       "X-LINKED: hemizygous mutation in males, biallelic mutations in females",
       "X-LINKED: hemizygous mutation in males, monoallelic mutations in females may cause disease (may be less severe, later onset than males)",
       "MITOCHONDRIAL", "Unknown", "", "MONOALLELIC, autosomal or pseudoautosomal, paternally imprinted (maternal allele expressed)"]
phdr = ["Entity Name", "Entity type", "Gene Symbol", "Sources(; separated)", "Level4", "Model_Of_Inheritance", "Phenotypes",
        "Omim", "GEL_Status", "EnsemblId(GRch37)", "EnsemblId(GRch38)", "HGNC", "Gene Entity Symbol"]
with open(os.path.join(out, "panelapp.tsv"), "w") as fh:
    fh.write("\t".join(phdr) + "\n")
    for i, (sym, hgnc, ens) in enumerate(genes):
        if i % 3 == 2:
            continue
        e38 = ens if i % 17 != 4 else ""
        fh.write("\t".join([sym, "gene", sym, "Expert Review Green;Literature", "Intellectual disability", moi[i % len(moi)],
                            "%s disorder" % sym, str(600000 + i), "3", "ENSG%011d" % i, e38, hgnc,
                            sym if i % 5 else sym + "1"]) + "\n")

# ------------------------------------------------- broken panels
with open(os.path.join(out, "g2p_unknown.csv"), "w") as fh:
    fh.write("gene,disease\nAPP,Alzheimer\n")
with open(os.path.join(out, "g2p_nosym.csv"), "w") as fh:
    fh.write("gene,allelic requirement,confidence\nAPP,monoallelic_autosomal,definitive\n")
with open(os.path.join(out, "g2p_unknown.csv.gz"), "w") as fh:
    fh.write("gene,disease\n")

# ------------------------------------------------- genotyped input
gts = ["0/1", "0/1", "1/1", "0/0", "./.", "1|0", "0|1", "0/1", "0/0", "1/1"]
recs = []
with open(os.path.join(root, "clinvar21.vcf")) as fh:
    n = 0
    for l in fh:
        if l.startswith("#"):
            continue
        n += 1
        if n % 11 and n % 97 != 5:
            continue
        f = l.rstrip("\n").split("\t")
        vid = f[2] if n % 13 else "."
        recs.append([f[0], f[1], vid, f[3], f[4], ".", ".", ".", "GT"] + [rnd.choice(gts) for _ in range(3)])
with open(os.path.join(out, "g2p_input.vcf"), "w") as fh:
    fh.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n")
    for r in recs:
        fh.write("\t".join(r) + "\n")

with open(os.path.join(out, "g2p_small.vcf"), "w") as fh:
    fh.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n")
    for r in recs[:150]:
        fh.write("\t".join(r) + "\n")

# ------------------------------------------------- variant include list
p = os.path.join(out, "include.vcf")
with open(p, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for i, r in enumerate(recs):
        if i % 9 == 0:
            fh.write("\t".join(r[:8]) + "\n")
subprocess.check_call(["bgzip", "-f", p])
subprocess.check_call(["tabix", "-f", "-p", "vcf", p + ".gz"])
print("G2P input:", len(recs), "variants,", len(rows), "panel rows")
