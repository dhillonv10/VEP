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

# ---------------------------------------------- per-transcript annotations
# Score files keyed by transcript and amino acids are built from an
# annotation of mixed21.vcf (vep-rs --tab, made here if missing).
annot = os.path.join(out, "annot.tsv")
if not os.path.exists(annot):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    subprocess.check_call([os.path.join(root, "target/release/vep-rs"), "-i", os.path.join(td, "mixed21.vcf"),
                           "--gff", os.path.join(td, "chr21.sorted.gff3.gz"), "--fasta", os.path.join(td, "chr21.fa"),
                           "--gff_vep_compat", "--tab", "--no_stats", "--force_overwrite", "-o", annot])
miss = []  # (pos, ref, alt, transcript, ref_aa, alt_aa, protein_pos, consequence)
cols = None
for l in open(annot):
    if l.startswith("##"):
        continue
    f = l.rstrip("\n").split("\t")
    if l.startswith("#"):
        cols = f
        continue
    h = dict(zip(cols, f))
    loc = h["Location"].split(":")[1]
    if "-" in loc or "/" not in h["Amino_acids"]:
        continue
    ref_aa, alt_aa = h["Amino_acids"].split("/")
    miss.append((int(loc), h["Allele"], h["Feature"], ref_aa, alt_aa, h["Protein_position"], h["Consequence"]))
miss = sorted(set(miss))

def ref_at(pos):
    return chr21[pos - 1].upper()

# REVEL (GRCh38 9-column layout)
p = os.path.join(out, "revel.tsv")
with open(p, "w") as fh:
    fh.write("#chr\thg19_pos\tgrch38_pos\tref\talt\taaref\taaalt\tREVEL\tEnsembl_transcriptid\n")
    byk = {}
    for pos, alt, tr, ra, aa, pp, csq in miss:
        byk.setdefault((pos, alt, ra, aa), []).append(tr)
    for (pos, alt, ra, aa), trs in sorted(byk.items()):
        k = rnd.random()
        if k < 0.1:
            continue
        if k < 0.2:
            aa = "W" if aa != "W" else "C"  # amino acid mismatch
        trl = ";".join(trs if k > 0.3 else trs[:1] + ["ENST00000000001"])
        if k > 0.9:
            trl = "."
        fh.write("21\t%d\t%d\t%s\t%s\t%s\t%s\t%.3f\t%s\n" % (pos + 1000, pos, ref_at(pos), alt, ra, aa, rnd.random(), trl))
bgzip_tabix(p, "-s", "1", "-b", "3", "-e", "3")

# AlphaMissense
p = os.path.join(out, "alphamissense.tsv")
with open(p, "w") as fh:
    fh.write("# Copyright 2023 DeepMind Technologies Limited\n#\n")
    fh.write("#CHROM\tPOS\tREF\tALT\tgenome\tuniprot_id\ttranscript_id\tprotein_variant\tam_pathogenicity\tam_class\n")
    for pos, alt, tr, ra, aa, pp, csq in miss:
        k = rnd.random()
        if k < 0.1 or "-" in pp:
            continue
        pv = "%s%s%s" % (ra, pp, aa if k > 0.2 else "W")
        score = rnd.random()
        cls = "likely_benign" if score < 0.34 else ("likely_pathogenic" if score > 0.564 else "ambiguous")
        tid = tr + ".%d" % rnd.randint(1, 9) if k > 0.3 else "ENST00000000002.1"
        fh.write("chr21\t%d\t%s\t%s\thg38\tP%05d\t%s\t%s\t%.4f\t%s\n" % (pos, ref_at(pos), alt, rnd.randint(0, 99999), tid, pv, score, cls))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# MPC (chrom pos ref alt gene_name ENST ... MPC)
p = os.path.join(out, "mpc.txt")
with open(p, "w") as fh:
    fh.write("#chrom\tpos\tref\talt\tgene_name\tENST\tENSG\tCCDS\tContext\tobs_exp\tMPC\n")
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if rnd.random() < 0.15:
            continue
        fh.write("21\t%d\t%s\t%s\tG\t%s\tENSG\tCCDS\tctx\t0.5\t%.5f\n" % (pos, ref_at(pos), alt, tr, rnd.uniform(0, 5)))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# ClinPred
p = os.path.join(out, "clinpred.txt")
with open(p, "w") as fh:
    fh.write("#Chr\tStart\tRef\tAlt\tClinPred_score\n")
    for pos, alt in sorted(set((m[0], m[1]) for m in miss)):
        if rnd.random() < 0.15:
            continue
        fh.write("21\t%d\t%s\t%s\t%.6f\n" % (pos, ref_at(pos), alt, rnd.random()))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# all input sites, VCF style (pos, ref, alt), for allele-keyed score files
sites = []
for f in inp:
    pos, ref = int(f[1]), f[3]
    for a in f[4].split(","):
        if a.startswith("<") or "[" in a or "]" in a or a == "*":
            continue
        sites.append((pos, ref, a))
sites = sorted(set(sites))

# BayesDel: chr pos ref alt score (SNVs and indels as given)
p = os.path.join(out, "bayesdel.txt")
with open(p, "w") as fh:
    fh.write("#Chr\tPos\tRef\tAlt\tBayesDel_nsfp33a_noAF\n")
    rows = []
    for pos, r, a in sites:
        if rnd.random() < 0.2:
            continue
        if len(r) != len(a) and r[0] == a[0]:
            r, a, pos = r[1:] or "-", a[1:] or "-", pos + 1
        rows.append((pos, r, a, rnd.uniform(-1.3, 0.8)))
    for row in sorted(rows):
        fh.write("21\t%d\t%s\t%s\t%.5f\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# FATHMM-MKL: chrom start end ref alt nc_score nc_groups c_score c_groups
p = os.path.join(out, "fathmm_mkl.txt")
with open(p, "w") as fh:
    for pos, r, a in sites:
        if len(r) != 1 or len(a) != 1 or rnd.random() < 0.2:
            continue
        fh.write("21\t%d\t%d\t%s\t%s\t%.5f\tAEFI\t%.5f\tAEFDBHCI\n" % (pos, pos + 1, r, a, rnd.random(), rnd.random()))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "3")

# MTR (GRCh37 layout; positions are those of the input here)
p = os.path.join(out, "mtr.txt")
with open(p, "w") as fh:
    fh.write("#CHROM\tGenomic_position\tREF\talt\tFeature\tprotein_position\tMTR\tFDR\tMTR_centile\n")
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if rnd.random() < 0.15:
            continue
        mtrv = "." if rnd.random() < 0.1 else "%.4f" % rnd.uniform(0, 2)
        fh.write("21\t%d\t%s\t%s\t%s\t%s\t%s\t%.4f\t%.3f\r\n" % (pos, ref_at(pos), alt, tr, pp, mtrv, rnd.random(), rnd.uniform(0, 100)))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# CAPICE: chrom pos ref alt score, VCF-style indels
p = os.path.join(out, "capice.tsv")
with open(p, "w") as fh:
    fh.write("#CHROM\tPOS\tREF\tALT\tscore\n")
    for pos, r, a in sites:
        if rnd.random() < 0.2:
            continue
        fh.write("21\t%d\t%s\t%s\t%.4f\n" % (pos, r, a, rnd.random()))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# EVE: VCF
p = os.path.join(out, "eve.vcf")
with open(p, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for pos, alt in sorted(set((m[0], m[1]) for m in miss)):
        if rnd.random() < 0.15:
            continue
        cl = ";".join("Class%d=%s" % (c, rnd.choice(["Benign", "Uncertain", "Pathogenic"])) for c in (10, 20, 25, 30, 40, 50, 60, 70, 75, 80, 90))
        info = "EVE=%.5f;EnsTranscript=ENST1;RevStr=True;%s" % (rnd.random(), cl)
        if rnd.random() < 0.1:
            info = cl + ";EVE=0.5"  # EVE last: no score parsed
        fh.write("21\t%d\t.\t%s\t%s\t.\t.\t%s\n" % (pos, ref_at(pos), alt, info))
bgzip_tabix(p, "-p", "vcf")

# VARITY: chr pos ref alt p_vid aa_pos aa_ref aa_alt R ER R_LOO ER_LOO
p = os.path.join(out, "varity.tsv")
with open(p, "w") as fh:
    fh.write("#chr\tnt_pos\tnt_ref\tnt_alt\tp_vid\taa_pos\taa_ref\taa_alt\tVARITY_R\tVARITY_ER\tVARITY_R_LOO\tVARITY_ER_LOO\n")
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if rnd.random() < 0.15 or "-" in pp:
            continue
        fh.write("21\t%d\t%s\t%s\tP%05d\t%s\t%s\t%s\t%.4f\t%.4f\t%.4f\t%.4f\n" % (pos, ref_at(pos), alt, rnd.randint(0, 99999), pp, ra, aa, rnd.random(), rnd.random(), rnd.random(), rnd.random()))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# PrimateAI
p = os.path.join(out, "PrimateAI_scores_v0.2_GRCh38_sorted.tsv")
with open(p, "w") as fh:
    fh.write("# PrimateAI scores (synthetic)\n#chr\tpos\tref\talt\trefAA\taltAA\tstrand_1pos\tucsc_gene\tExAC_coverage\tprimateDL_score\n")
    for pos, alt in sorted(set((m[0], m[1]) for m in miss)):
        if rnd.random() < 0.15:
            continue
        fh.write("chr21\t%d\t%s\t%s\tA\tV\t1\tuc001\t50\t%.6f\n" % (pos, ref_at(pos), alt, rnd.random()))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# dbscSNV: header without '#', skipped with -S 1; splice-region SNVs
p = os.path.join(out, "dbscSNV1.1_GRCh38.txt")
with open(p, "w") as fh:
    fh.write("chr\thg38_pos\tref\talt\thg19_chr\tpos\tRefSeq?\tEnsembl?\tRefSeq_region\tRefSeq_gene\tEnsembl_region\tEnsembl_gene\tada_score\trf_score\n")
    for pos, r, a in sites:
        if len(r) != 1 or len(a) != 1 or rnd.random() < 0.3:
            continue
        ada = "." if rnd.random() < 0.1 else "%.6f" % rnd.random()
        fh.write("21\t%d\t%s\t%s\t21\t%d\tY\tY\texonic\tG\texonic\tENSG1\t%s\t%.3f\n" % (pos, r, a, pos + 1000, ada, rnd.random()))
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2", "-c", "c")

# gnomAD coverage: 13 columns and the 14 column layout
for name, extra in (("gnomad_cov.tsv", 0), ("gnomad_cov14.tsv", 1)):
    p = os.path.join(out, name)
    with open(p, "w") as fh:
        if extra:
            fh.write("#chrom\tpos\tmean\tmedian_approx\ttotal_DP\tover_1\tover_5\tover_10\tover_15\tover_20\tover_25\tover_30\tover_50\tover_100\n")
        else:
            fh.write("#chrom\tpos\tmean\tmedian\t1\t5\t10\t15\t20\t25\t30\t50\t100\n")
        done = set()
        for f in inp:
            pos = int(f[1])
            for q in range(pos - 2, pos + len(f[3]) + 2):
                if q in done or rnd.random() < 0.2:
                    continue
                done.add(q)
        for q in sorted(done):
            vals = ["%.2f" % rnd.uniform(10, 40), str(rnd.randint(10, 40))] + (["%d" % rnd.randint(1000, 9999)] if extra else [])
            vals += ["%.4f" % rnd.random() for _ in range(9)]
            fh.write("21\t%d\t%s\n" % (q, "\t".join(vals)))
    bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# ------------------------------------------------- gene level score files
import gzip
genes, trs = {}, []
for l in gzip.open(os.path.join(td, "chr21.sorted.gff3.gz"), "rt"):
    if l.startswith("#"):
        continue
    f = l.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if a.get("ID", "").startswith("gene:"):
        genes[a["ID"][5:]] = (a.get("Name"), int(f[3]), int(f[4]))
    elif a.get("ID", "").startswith("transcript:") and a.get("Parent", "").startswith("gene:"):
        trs.append((a["ID"][11:], a["Parent"][5:], int(f[3]), int(f[4])))
all_trs = list(trs)
names = sorted(set(n for n, _, _ in genes.values() if n))

with open(os.path.join(out, "pLI_values.txt"), "w") as fh:
    fh.write("gene\tpLI\n")
    for n in names:
        if rnd.random() < 0.8:
            fh.write("%s\t%s\n" % (n.upper() if rnd.random() < 0.5 else n, rnd.choice(["%.6f" % rnd.random(), "1", "0", "NA", "%.3e" % (rnd.random() / 1e4)])))
with open(os.path.join(out, "pLI_transcript.txt"), "w") as fh:
    fh.write("transcript\tpLI\n")
    for t, g, s0, e0 in trs:
        if rnd.random() < 0.8:
            fh.write("%s\t%.5f\n" % (t, rnd.random()))
with open(os.path.join(out, "LoFtool_scores.txt"), "w") as fh:
    fh.write("Gene\tLoFtool_percentile\n")
    for n in names:
        if rnd.random() < 0.8:
            fh.write("%s\t%s\n" % (n, rnd.choice(["%.10f" % rnd.random(), "%.3e" % (rnd.random() / 1e5), "0.5", "1"])))

# LOEUF (gnomAD v4 constraint layout: gene gene_id transcript ... lof.oe_ci.upper at 22)
p = os.path.join(out, "loeuf.tsv")
with open(p, "w") as fh:
    cols = ["gene", "gene_id", "transcript"] + ["c%d" % i for i in range(3, 22)] + ["lof.oe_ci.upper", "chromosome", "start", "end"]
    fh.write("#" + "\t".join(cols) + "\n")
    rows = []
    for t, g, s0, e0 in trs:
        if rnd.random() < 0.3:
            continue
        v = ["x"] * len(cols)
        v[0], v[1], v[2] = (genes.get(g, ("",))[0] or "NA"), g, t
        v[22] = rnd.choice(["%.3f" % rnd.uniform(0.1, 2), "NA", "%.3f" % rnd.uniform(0.1, 2)])
        v[23], v[24], v[25] = "21", str(s0), str(e0)
        rows.append((s0, e0, v))
    for s0, e0, v in sorted(rows, key=lambda r: (r[0], r[1])):
        fh.write("\t".join(v) + "\n")
bgzip_tabix(p, "-s", "24", "-b", "25", "-e", "26")

# SpliceAI: VCF, one line per (variant, gene); SNV and indel files
gene_iv = sorted((st, en, n) for n, st, en in genes.values() if n)
def genes_at(pos):
    return [n for st, en, n in gene_iv if st <= pos <= en]
for kind in ("snv", "indel"):
    p = os.path.join(out, "spliceai_%s.vcf" % kind)
    rows = []
    for pos, r, a in sites:
        if (len(r) == 1 and len(a) == 1) != (kind == "snv") or rnd.random() < 0.15:
            continue
        here = genes_at(pos)
        if rnd.random() < 0.2:
            here = here + [rnd.choice(names)]
        for n in here:
            ds = ["%.2f" % rnd.choice([0, 0, rnd.random()]) for _ in range(4)]
            dp = ["%d" % rnd.randint(-50, 50) for _ in range(4)]
            rows.append((pos, r, a, "SpliceAI=%s|%s|%s|%s" % (a, n, "|".join(ds), "|".join(dp))))
    with open(p, "w") as fh:
        fh.write("##fileformat=VCFv4.0\n##INFO=<ID=SpliceAI,Number=.,Type=String,Description=\"SpliceAIv1.3 variant annotation. These include delta scores (DS) and delta positions (DP) for acceptor gain (AG), acceptor loss (AL), donor gain (DG), and donor loss (DL). Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL\">\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos, r, a, info in sorted(rows, key=lambda x: x[0]):
            fh.write("21\t%d\t.\t%s\t%s\t.\t.\t%s\n" % (pos, r, a, info))
    bgzip_tabix(p, "-p", "vcf")

# dbNSFP (4.x layout subset), with a readme and a replacement logic file
nsfp_cols = ["chr", "pos(1-based)", "ref", "alt", "aaref", "aaalt", "rs_dbSNP", "hg19_chr", "hg19_pos(1-based)",
             "genename", "Ensembl_geneid", "Ensembl_transcriptid", "SIFT_score", "SIFT_pred", "LRT_score",
             "MutationTaster_score", "Interpro_domain", "GERP++_RS"]
by_site = {}
for pos, alt, tr, ra, aa, pp, csq in miss:
    by_site.setdefault((pos, alt), []).append((tr, ra, aa))
p = os.path.join(out, "dbNSFP4.9c_test.txt")
with open(p, "w") as fh:
    fh.write("#" + "\t".join(nsfp_cols) + "\n")
    fh.write("1\t1010000\tA\tG\tK\tE\t.\t1\t945000\tX\tENSG1;ENSG1\tENST1;ENST2\t0.1;0.2\tD;T\t0.3\t0.9;0.8\tdom\t3.1\n")
    for (pos, alt), lst in sorted(by_site.items()):
        if rnd.random() < 0.1:
            continue
        trs = [t for t, _, _ in lst]
        if rnd.random() < 0.3:
            trs.append("ENST%011d" % rnd.randint(1, 10 ** 9))
        ra, aa = lst[0][1], lst[0][2]
        if rnd.random() < 0.1:
            aa = "W" if aa != "W" else "C"
        ra, aa = ra.replace("*", "X"), aa.replace("*", "X")
        def per_tr(fmt):
            v = [fmt() for _ in trs]
            if rnd.random() < 0.1:
                v = v[:-1]  # count mismatch
            return ";".join(v)
        row = ["21", str(pos), ref_at(pos), alt, ra, aa, "rs%d" % rnd.randint(1, 10 ** 8), "21", str(pos - 1000),
               "G", ";".join("ENSG1" for _ in trs), ";".join(trs),
               per_tr(lambda: "%.3f" % rnd.random()), per_tr(lambda: rnd.choice(["D", "T", "."])),
               "." if rnd.random() < 0.2 else "%.3f" % rnd.random(),
               per_tr(lambda: "%.2f" % rnd.random()), rnd.choice([".", "Dom A|Dom B", "Kinase;like"]), "%.2f" % rnd.uniform(-5, 6)]
        if rnd.random() < 0.05:
            row = row[:-1] + [""]  # trailing empty field
        fh.write("\t".join(row) + "\n")
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")
with open(os.path.join(out, "dbNSFP4.9c_readme.txt"), "w") as fh:
    fh.write("dbNSFP v4.9c\n\nColumns:\n")
    for i, c in enumerate(nsfp_cols):
        fh.write("%d\t%s: description of   %s\r\n" % (i + 1, c, c))
        if i % 3 == 0:
            fh.write("\t\tcontinued   text for %s\n" % c)
    fh.write("\nend\n")
with open(os.path.join(out, "dbnsfp_repl.txt"), "w") as fh:
    fh.write("colname from to\ndefault ; ,\ndefault | &\nInterpro_domain ; :\n")

# plugin data shipped with VEP_plugins (MaxEntScan's score tables, ...)
vp = os.environ.get("VEP_PLUGINS")
if vp:
    for d in ("maxEntScan",):
        link = os.path.join(out, d)
        if os.path.isdir(os.path.join(vp, d)) and not os.path.exists(link):
            os.symlink(os.path.join(vp, d), link)

# TranscriptAnnotator: chr pos ref alt transcript, then values
p = os.path.join(out, "tr_annot.txt")
with open(p, "w") as fh:
    fh.write("#chrom\tpos\tref\talt\ttranscript\t score \tlabel\tnote\n")
    rows = []
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if rnd.random() < 0.2:
            continue
        t = tr if rnd.random() < 0.9 else "ENST00000000001"
        note = rnd.choice(["", "x", " padded "])
        rows.append((pos, ref_at(pos), alt, t, "%.3f" % rnd.random(), rnd.choice(["A", "B"]), note))
    for row in sorted(rows):
        fh.write("21\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# PhenotypeOrthologous: GFF-like, attributes keyed by gene
p = os.path.join(out, "pheno_ortho.gff")
with open(p, "w") as fh:
    rows = []
    for gid, (n, st, en) in genes.items():
        if rnd.random() < 0.3:
            continue
        at = ["gene_id=" + gid]
        if rnd.random() < 0.7:
            at.append("Rat_gene_id=ENSRNOG%011d" % rnd.randint(1, 10 ** 6))
            at.append("Rat_Orthologous_phenotype=" + "| ".join(rnd.sample(["small body", "abnormal heart", "increased weight", "decreased fertility"], rnd.randint(1, 3))))
        if rnd.random() < 0.7:
            at.append("Mouse_gene_id=ENSMUSG%011d" % rnd.randint(1, 10 ** 6))
            if rnd.random() < 0.8:
                at.append("Mouse_Orthologous_phenotype=" + "|".join(rnd.sample(["lethality", "abnormal behavior", "short tail"], rnd.randint(1, 2))))
        rows.append((st, en, ";".join(at)))
    for st, en, a in sorted(rows):
        fh.write("21\tEnsembl\tgene\t%d\t%d\t.\t+\t.\t%s\n" % (st, en, a))
bgzip_tabix(p, "-p", "gff")

# FunMotifs: intervals with a header line naming the columns
p = os.path.join(out, "funmotifs.bed")
with open(p, "w") as fh:
    fh.write("#chr\tstart\tend\tmotif\tscore\tTFexpr \tTissue\n")
    rows = []
    for pos, r, a in sites:
        if rnd.random() < 0.5:
            continue
        st = pos - rnd.randint(0, 10)
        rows.append((st, st + rnd.randint(5, 20), "MA%04d.1" % rnd.randint(1, 999), "%.3f" % rnd.random(), rnd.choice(["0.5", ""]), rnd.choice(["liver", "blood"])))
    for row in sorted(rows):
        fh.write("21\t%d\t%d\t%s\t%s\t%s\t%s\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "3")

# Geno2MP: VCF with HPO counts
p = os.path.join(out, "geno2mp.vcf")
with open(p, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n")
    fh.write('##INFO=<ID=HPO_CT,Number=1,Type=Integer,Description="Number of HPO profiles">\n')
    fh.write('##INFO=<ID=AFF_CT,Number=1,Type=Integer,Description="Affected individuals, count">\n')
    fh.write('##INFO=<ID=GRCh37,Number=1,Type=String,Description="GRCh37 position">\n')
    fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for pos, r, a in sites:
        if rnd.random() < 0.3:
            continue
        info = "HPO_CT=%d;AFF_CT=%d" % (rnd.randint(1, 30), rnd.randint(0, 5))
        if rnd.random() < 0.5:
            info += ";GRCh37=21_%d" % (pos + 1000)
        fh.write("21\t%d\t.\t%s\t%s\t.\t.\t%s\n" % (pos, r, a, info))
bgzip_tabix(p, "-p", "vcf")

# PON-P2: chr start end ref alt . aa pred . class
p = os.path.join(out, "ponp2.txt")
with open(p, "w") as fh:
    rows = []
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if "missense" not in csq or rnd.random() < 0.2:
            continue
        a = ra + pp + aa if rnd.random() < 0.8 else (aa + pp + ra if rnd.random() < 0.5 else "X1Y")
        rows.append((pos, pos, ref_at(pos), alt, a, rnd.choice(["Pathogenic", "Neutral", "Unknown"]), "%.3f" % rnd.random()))
    for row in sorted(set(rows)):
        fh.write("21\t%d\t%d\t%s\t%s\tx\t%s\t%s\tx\t%s\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "3")

# Enformer: VCF on chr-prefixed names, PCs before SAD and SAR
p = os.path.join(out, "enformer.vcf")
with open(p, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for pos, r, a in sites:
        if rnd.random() < 0.3:
            continue
        info = "PC=%s;SAD=%.4f;SAR=%.4f" % (",".join("%.2f" % rnd.uniform(-1, 1) for _ in range(3)), rnd.uniform(-1, 1), rnd.uniform(-1, 1))
        if rnd.random() < 0.05:
            info = "PC=0.1"
        fh.write("chr21\t%d\t.\t%s\t%s\t.\t.\t%s\n" % (pos, r, a, info))
bgzip_tabix(p, "-p", "vcf")

# satMutMPRA: one row per tested substitution
p = os.path.join(out, "satmutmpra.tsv")
with open(p, "w") as fh:
    fh.write("#Chromosome\tstart\tend\tRef\tAlt\tTags\tDNA\tRNA\tValue\tP-Value\tElement\n")
    rows = []
    for pos, r, a in sites:
        if len(r) != 1 or len(a) != 1 or rnd.random() < 0.4:
            continue
        for _ in range(rnd.randint(1, 3)):
            el = rnd.choice(["LDLR", "LDLR.2", "SORT1", "TERT-GBM", "F9"])
            pval = rnd.choice(["1e-7", "0.00002", "3e-6", "0.5"])
            rows.append((pos, pos, r, rnd.choice([a, a, "N"]), rnd.randint(1, 50), rnd.randint(1, 900), rnd.randint(1, 900), "%.2f" % rnd.uniform(-2, 2), pval, el))
        # (no duplicate rows: VEP's de-duplication joins the values of a
        # hash, so whether it removes one depends on Perl's hash order)
    for row in sorted(set(rows)):
        fh.write("21\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "3")

# AVADA: VCF-like rows with PMIDs and the gene they were found for
gene_iv_ids = [(st, en, gid, n) for gid, (n, st, en) in genes.items()]
def gene_ids_at(pos):
    return [(gid, n) for st, en, gid, n in gene_iv_ids if st <= pos <= en]
p = os.path.join(out, "avada.vcf")
with open(p, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    rows = []
    for pos, r, a in sites:
        here = gene_ids_at(pos)
        if not here or rnd.random() < 0.3:
            continue
        for _ in range(rnd.randint(1, 3)):
            gid, n = rnd.choice(here)
            info = ["PMID=%d" % rnd.randint(10 ** 7, 4 * 10 ** 7)]
            if rnd.random() < 0.9:
                info.append("ENSEMBL_ID=" + (gid if rnd.random() < 0.8 else "ENSG00000000001"))
            if n and rnd.random() < 0.9:
                info.append("GENE_SYMBOL=" + n)
            info.append("REFSEQ_ID=NM_%06d.1" % rnd.randint(1, 999999))
            info.append("ORIGINAL_VARIANT_STRING=c.%d%s>%s" % (rnd.randint(1, 3000), r[:1], a[:1]))
            rows.append((pos, r, rnd.choice([a, a, a, "N"]), ";".join(info)))
        # (no repeated rows: in JSON VEP finds repeats by joining hash
        # values, which depends on Perl's hash order)
    for pos, r, a, info in sorted(set(rows)):
        fh.write("21\t%d\t.\t%s\t%s\t.\t.\t%s\n" % (pos, r, a, info))
bgzip_tabix(p, "-p", "vcf")

# Mastermind: VCF on RefSeq chromosome names, MMID3 keys of every kind
def comp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
p = os.path.join(out, "mastermind.vcf")
with open(p, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    rows = []
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if rnd.random() < 0.3:
            continue
        g = rnd.choice(names)
        pn = pp.split("-")[0]
        kind = rnd.random()
        if kind < 0.5:
            key = "%s:%s%s%s" % (g, ra, pn, aa)
        elif kind < 0.6:
            key = "%s:%s%sX" % (g, ra, pn)
        elif kind < 0.7:
            key = "%s:%s%sfs" % (g, ra, pn)
        elif kind < 0.8:
            key = "%s:%s%d%s" % (g, ra, int(pn) + 1, aa)
        else:
            key = "%s:%s%s%s,%s:UTR" % (g, ra, pn, aa, g)
        r = ref_at(pos)
        if rnd.random() < 0.15:
            r, alt = comp(r), comp(alt)
        rows.append((pos, r, alt, key))
    for pos, r, a in sites:
        if rnd.random() < 0.25:
            continue
        g = rnd.choice(names)
        key = rnd.choice(["%s:UTR", "%s:UTRs", "%s:UTRi", "%s:IVS3sd", "%s:E4int", "%s:L%dfs" % ("%s", rnd.randint(1, 900)), "%s:Q%dX" % ("%s", rnd.randint(1, 900))]) % g
        rows.append((pos, r, a, key))
    for pos, r, a, key in sorted(set(rows)):
        info = "MMCNT1=%d;MMCNT2=%d;MMCNT3=%d;MMID3=%s" % (rnd.randint(0, 9), rnd.randint(0, 20), rnd.randint(0, 40), key)
        fh.write("NC_000021.9\t%d\t.\t%s\t%s\t.\t.\t%s\n" % (pos, r, a, info))
bgzip_tabix(p, "-p", "vcf")

# MaveDB: variant rows with HGVS and the transcript the experiment used
AA3 = dict(A="Ala", C="Cys", D="Asp", E="Glu", F="Phe", G="Gly", H="His", I="Ile", K="Lys", L="Leu", M="Met",
           N="Asn", P="Pro", Q="Gln", R="Arg", S="Ser", T="Thr", V="Val", W="Trp", Y="Tyr")
AA3["*"] = "Ter"
p = os.path.join(out, "mavedb.tsv")
with open(p, "w") as fh:
    fh.write("#chrom\tstart\tend\tref\talt\turn\tscore\tnt\tpro\thgvs\trefseq\tdoi\n")
    rows = []
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if rnd.random() < 0.4 or "-" in pp:
            continue
        k = rnd.random()
        a3 = lambda x: "".join(AA3.get(c, "Xaa") for c in x)
        if k < 0.4:
            hg = "NP_%06d.1:p.%s%s%s" % (rnd.randint(1, 99999), a3(ra), pp, a3(aa))
        elif k < 0.5:
            hg = "p.%s%s%s" % (ra, pp, aa if aa != ra else "=")
        elif k < 0.6:
            hg = "NP_1.1:p.%s%s%s" % (a3(ra), int(pp) + 1, a3(aa))
        elif k < 0.7:
            hg = "NP_1.1:p.[%s%s%s;Gly1Ala]" % (a3(ra), pp, a3(aa))
        elif k < 0.8:
            hg = "c.%dA>G" % rnd.randint(1, 900)
        else:
            hg = ""
        refseq = rnd.choice([tr, tr, "", "ENST00000000001"])
        score = rnd.choice(["%.3f" % rnd.uniform(-3, 3), "0", ""])
        rows.append((pos, pos, ref_at(pos), alt, "urn:mavedb:%08d-a-1" % rnd.randint(1, 999), score, "c.%dA>G" % rnd.randint(1, 900), hg, hg, refseq, "10.1000/%d" % rnd.randint(1, 9999)))
    for pos, r, a in sites:
        if len(r) == len(a) or rnd.random() < 0.6:
            continue
        rows.append((pos, pos + len(r) - 1, r, a, "urn:mavedb:00000001-b-1", "%.2f" % rnd.random(), "c.1del", "", "", "", "10.1000/1"))
    for row in sorted(set(rows)):
        fh.write("21\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "3")

# SpliceVault: rows per transcript with ranked events
p = os.path.join(out, "splicevault.tsv")
with open(p, "w") as fh:
    fh.write("#CHROM\tPOS\tREF\tALT\tTRANSCRIPT_ID\tSITE_TYPE\tSITE_LOC\tSPLICEAI_DELTA\tOUT_OF_FRAME_EVENTS\tTOP_EVENTS\tSAMPLE_COUNT\tMAX_DEPTH\n")
    rows = []
    trs_by_pos = sorted((st, en, tid) for tid, gid, st, en in all_trs)
    for pos, r, a in sites:
        here = [tid for st, en, tid in trs_by_pos if st <= pos <= en]
        if not here or rnd.random() < 0.4:
            continue
        for tid in rnd.sample(here, min(len(here), rnd.randint(1, 3))):
            ev = "|".join("%d;%s;%s;%d%%;%s" % (i + 1, rnd.choice(["ES", "CD", "CA"]), rnd.choice(["exon skip", "cryptic donor"]), rnd.randint(1, 99), rnd.choice(["in-frame", "frameshift"])) for i in range(rnd.randint(1, 4)))
            rows.append((pos, r, a, tid, rnd.choice(["donor", "acceptor"]), pos + rnd.randint(-5, 5), "%.2f" % rnd.random(), "%d/4" % rnd.randint(0, 4), ev, rnd.randint(1, 300), rnd.randint(1, 900)))
    for row in sorted(set(rows)):
        fh.write("21\t%d\t%s\t%s\t%s\t%s\t%d\t%s\t%s\t%s\t%d\t%d\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# OpenTargets: L2G rows per variant and gene
p = os.path.join(out, "opentargets.tsv")
with open(p, "w") as fh:
    fh.write("##source=test\n#chrom\tpos\tref\talt\tgeneId\tl2g\tstudyId\n")
    rows = []
    for pos, r, a in sites:
        here = gene_ids_at(pos)
        if rnd.random() < 0.5:
            continue
        for _ in range(rnd.randint(1, 3)):
            gid = rnd.choice(here)[0] if here else "ENSG00000000001"
            rows.append((pos, r, a, gid, rnd.choice(["%.3f" % rnd.random(), "0"]), "GCST%06d" % rnd.randint(1, 99999)))
    for row in sorted(set(rows)):
        fh.write("21\t%d\t%s\t%s\t%s\t%s\t%s\n" % row)
bgzip_tabix(p, "-s", "1", "-b", "2", "-e", "2")

# IntAct: a tabix mapping file (variant -> protein change) and the mutation
# file it points into
pmap = os.path.join(out, "intact_map.tsv")
pmut = os.path.join(out, "intact_mutations.tsv")
with open(pmap, "w") as fm, open(pmut, "w") as fu:
    rows = []
    for pos, alt, tr, ra, aa, pp, csq in miss:
        if "missense" not in csq or "-" in pp or rnd.random() < 0.4:
            continue
        a3 = lambda x: "".join(AA3.get(c, "Xaa") for c in x)
        des = "p.%s%s%s" % (a3(ra), pp, a3(aa))
        acc = "P%05d" % rnd.randint(1, 99999)
        rows.append((pos, pos, ref_at(pos), alt, acc + ":" + des))
        for k in range(rnd.randint(0, 4)):
            org = rnd.choice(["9606 - Homo sapiens", " 9606 - human", "10090 - Mus musculus"])
            ip = rnd.choice(["uniprotkb:%s(protein(MI:0326), 9606 - Homo sapiens)|uniprotkb:Q%04d(protein(MI:0326), 9606 - Homo sapiens)" % (acc, rnd.randint(1, 9999)), "uniprotkb:%s" % acc])
            ft = rnd.choice(["mutation decreasing interaction(MI:0119)", "mutation(MI:0118)", "mutation with no effect"])
            fields = ["EBI-%d" % rnd.randint(1, 10 ** 6), "%s:%s" % (acc, des if rnd.random() < 0.9 else "p.Gly1Ala"), "%s-%s" % (pp, pp), ra, aa, ft,
                      rnd.choice(["note one", "note two"]), "uniprotkb:" + acc, acc if rnd.random() < 0.9 else "OTHER", "protein %d" % k, org, ip,
                      "pubmed:%d" % rnd.randint(10 ** 7, 3 * 10 ** 7), "Fig %d" % rnd.randint(1, 9), "EBI-%d" % rnd.randint(1, 50)]
            fu.write("\t".join(fields) + "\n")
    for row in sorted(set(rows)):
        fm.write("21\t%d\t%d\t%s\t%s\t.\t%s\n" % row)
bgzip_tabix(pmap, "-s", "1", "-b", "2", "-e", "3")

# ReferenceQuality: GRC issues on the RefSeq chromosome name
p = os.path.join(out, "refquality.gff")
with open(p, "w") as fh:
    rows = []
    for pos, r, a in sites:
        if rnd.random() < 0.7:
            continue
        st = pos - rnd.randint(0, 500)
        en = pos + rnd.randint(0, 500)
        st2 = rnd.choice(["Open", "Resolved", "Under Review"])
        note = "chr=21;status=%s;type=%s;affectVersion=GRCh38.p13;fixVersion=;key=HG-%d" % (st2, rnd.choice(["Clone Problem", "Path Problem"]), rnd.randint(1, 3000))
        k = rnd.random()
        if k < 0.1:
            note = "type=Variation;key=HG-%d" % rnd.randint(1, 3000)
        elif k < 0.15:
            note = note + ";summary=odd=pair"
        rows.append((st, en, note))
    for st, en, note in sorted(rows):
        fh.write("NC_000021.9\tGRC\tissue\t%d\t%d\t.\t+\t.\t%s\n" % (st, en, note))
bgzip_tabix(p, "-p", "gff")

# StructuralVariantOverlap: reference SVs around the test SVs, plus small
# variants
svs = []
for l in open(os.path.join(td, "sv21.vcf")):
    if l.startswith("#"):
        continue
    f = l.rstrip("\n").split("\t")
    info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
    if "END" in info:
        svs.append((int(f[1]), int(info["END"]), info.get("SVTYPE", "")))
for name, chrname in (("sv_ref", "21"), ("sv_ref_chr", "chr21")):
    p = os.path.join(out, name + ".vcf")
    with open(p, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of SV">\n')
        fh.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n')
        fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency, overall">\n')
        fh.write('##INFO=<ID=POPMAX_AF,Number=1,Type=Float,Description="Max AF">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        rows = []
        for st, en, ty in svs:
            ln = en - st
            for k in range(rnd.randint(0, 3)):
                s2 = st + int(ln * rnd.uniform(-0.15, 0.15))
                e2 = en + int(ln * rnd.uniform(-0.15, 0.15))
                if e2 <= s2:
                    continue
                t2 = rnd.choice([ty, ty, "DEL", "DUP", "INV", "BND"]) or "DEL"
                alt = "<%s>" % (t2 if t2 != "CNV" else "CN2")
                info = "SVTYPE=%s;END=%d" % (t2, e2)
                if rnd.random() < 0.7:
                    info += ";AF=%.4f" % rnd.random()
                if rnd.random() < 0.5:
                    info += ";POPMAX_AF=%.3f" % rnd.random()
                sid = rnd.choice(["gnomAD-SV_%d" % rnd.randint(1, 99999), "."])
                rows.append((s2, sid, "N", alt, info))
        for pos, r, a in sites[:: 7]:
            rows.append((pos, "small%d" % pos, r, a, "AF=0.%d" % rnd.randint(1, 9)))
        for row in sorted(set(rows)):
            fh.write("%s\t%d\t%s\t%s\t%s\t.\tPASS\t%s\n" % ((chrname,) + row))
    bgzip_tabix(p, "-p", "vcf")

# ------------------------------------------------------------------ GWAS
# NHGRI-EBI GWAS Catalog associations, with the cases the parser treats
# specially (risk alleles with '?', multi-SNP rows, beta units, ratios)
cols = ["DATE ADDED TO CATALOG", "PUBMEDID", "FIRST AUTHOR", "DATE", "JOURNAL", "LINK", "STUDY",
        "DISEASE/TRAIT", "INITIAL SAMPLE SIZE", "REPLICATION SAMPLE SIZE", "REGION", "CHR_ID", "CHR_POS",
        "REPORTED GENE(S)", "MAPPED_GENE", "STRONGEST SNP-RISK ALLELE", "SNPS", "MERGED", "SNP_ID_CURRENT",
        "CONTEXT", "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG", "OR or BETA", "95% CI (TEXT)",
        "MAPPED_TRAIT", "MAPPED_TRAIT_URI", "STUDY ACCESSION"]
snv_sites = [x for x in sites if len(x[1]) == 1 and len(x[2]) == 1]
gw = rnd.sample(snv_sites, 400)
grows = []
genes_txt = ["APP", "SOD1, RUNX1", "NR", "-", "DYRK1A \u2013 KCNJ6", "intergenic", "CBS?", "BACE2;\u00e9TS2"]
ratios = [("1.25", "[1.1-1.4]"), ("0.85", "[0.80-0.90] unit decrease"), ("2", "[1.5-2.5]"),
          ("0.00", ""), (".034", "[0.02-0.05] (\u00b5g/dL) increase"), ("", ""), ("1.5", "NR"), ("12.3.4", "z-score increase")]
for i, (pos, r, a) in enumerate(sorted(gw)):
    rs = "rs%d" % (100000 + i)
    k = i % 10
    allele = a if k != 3 else r
    risk = "%s-%s" % (rs, allele)
    snps, chrs, poss = rs, "21", str(pos)
    if k == 4:
        risk = "%s-?" % rs
    if k == 5 and i + 1 < len(gw):
        p2, r2, a2 = sorted(gw)[i + 1]
        rs2 = "rs%d" % (900000 + i)
        snps = "%s x %s" % (rs, rs2)
        risk = "%s-%s; %s-%s" % (rs, allele, rs2, a2)
        chrs, poss = "21;21", "%d;%d" % (pos, p2)
    if k == 6:
        risk = "%s-%s,rs%d-%s" % (rs, allele, 100000 + i + 1, "T")
    trait = "Trait %d" % (i % 7) if k != 7 else ""
    ratio, ci = ratios[i % len(ratios)]
    uri = ["http://www.ebi.ac.uk/efo/EFO_000%d" % (i % 9), "http://www.ebi.ac.uk/efo/EFO_0001,http://purl.obolibrary.org/obo/MONDO_0004975", ""][i % 3]
    row = ["2020-01-%02d" % (1 + i % 28), str(30000000 + i), "Author%d" % i, "2019-12-01", "Journal", "www.ncbi.nlm.nih.gov/pubmed/%d" % (30000000 + i),
           "Study %d" % i, trait, "1000 cases", "NA", "21q22", chrs, poss, genes_txt[i % len(genes_txt)], "MAPPED",
           risk, snps, "0", str(100000 + i), "intron_variant", "0.%d" % (i % 10), ["%dE-%d" % (1 + i % 9, 5 + i % 20), "", "0"][i % 7 % 3],
           "6", ratio, ci, "trait", uri, "GCST%06d" % i]
    if i % 11 == 0:
        while row and row[-1] == "":
            row.pop()
        row = row[:-1]
    grows.append("\t".join(row))
p = os.path.join(out, "gwas_catalog.tsv")
with open(p, "w", encoding="utf-8") as fh:
    fh.write("\t".join(cols) + "\n")
    for l in grows:
        fh.write(l + "\n")
subprocess.check_call("gzip -c %s > %s.gz" % (p, os.path.join(out, "gwas_catalog2.tsv")), shell=True)

# GWAS summary statistics (harmonised) file
p = os.path.join(out, "34012112-GCST90000123-EFO_0004340.h.tsv")
with open(p, "w") as fh:
    fh.write("hm_variant_id\thm_rsid\thm_chrom\thm_pos\thm_other_allele\thm_effect_allele\thm_beta\tp_value\tstandard_error\thm_odds_ratio\n")
    for i, (pos, r, a) in enumerate(sorted(rnd.sample(snv_sites, 300))):
        c, q = "21", str(pos)
        if i % 17 == 0:
            c = "NA"
        if i % 19 == 0:
            q = "NA"
        eff = a if i % 5 else r
        fh.write("21_%d_%s_%s\trs%d\t%s\t%s\t%s\t%s\t%.4f\t%s\t0.01\t%.3f\n" % (
            pos, r, a, 500000 + i, c, q, r, eff, rnd.uniform(-1, 1), ["%.2e" % rnd.random(), "0"][i % 9 == 0], rnd.uniform(0.5, 2)))

# -------------------------------------------------------------------- GO
def go_terms(i):
    t = ["GO:0005737:cytoplasm", "GO:0003677:DNA_binding", "GO:0006355:regulation_of_transcription-_DNA-templated",
         "GO:0000001:", "GO:0016020:membrane:extra"]
    return ",".join(t[j % len(t)] for j in range(i % 3 + 1 + (i % 2), i % 3 + 3 + (i % 2)))

def go_gff(path, recs):
    with open(path, "w") as fh:
        fh.write("##gff-version 1.10\n")
        for c, typ, st, en, strand, ident, terms in sorted(recs, key=lambda x: (x[0], x[2])):
            fh.write("%s\tGO\t%s\t%d\t%d\t.\t%s\t.\tID=%s;Ontology_term=%s\n" % (c, typ, st, en, strand, ident, terms))
    bgzip_tabix(path, "-p", "gff")

gtr = [t for i, t in enumerate(all_trs) if i % 3 != 1]
recs = [("21", "Transcript", st, en, "+", tid, go_terms(i)) for i, (tid, gid, st, en) in enumerate(gtr)]
recs += [("21", "Transcript", st, en, "-", tid + "_other", go_terms(i + 1)) for i, (tid, gid, st, en) in enumerate(gtr[::7])]
go_gff(os.path.join(out, "go_tr.gff"), recs)
gg = [(g, v) for i, (g, v) in enumerate(sorted(genes.items())) if i % 4 != 2]
go_gff(os.path.join(out, "go_gene.gff"), [("21", "Gene", st, en, "+", gid, go_terms(i)) for i, (gid, (n, st, en)) in enumerate(gg)])
go_gff(os.path.join(out, "go_symbol.gff"), [("21", "Gene", st, en, "+", n, go_terms(i)) for i, (gid, (n, st, en)) in enumerate(gg) if n])
os.makedirs(os.path.join(out, "go_dir"), exist_ok=True)
for src, dst in (("go_tr", "GO.pm_homo_sapiens_115_GRCh38"), ("go_gene", "GO.pm_homo_sapiens_115_GRCh38_gene")):
    for ext in (".gff.gz", ".gff.gz.tbi"):
        subprocess.check_call(["cp", os.path.join(out, src + ext), os.path.join(out, "go_dir", dst + ext)])

# ------------------------------------------------------------- SubsetVCF
p = os.path.join(out, "subset.vcf")
with open(p, "w") as fh:
    fh.write("##fileformat=VCFv4.2\n")
    fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n')
    fh.write('##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n')
    fh.write('##INFO=<ID=AF_popmax,Number=A,Type=Float,Description="Maximum allele frequency, any population">\n')
    fh.write('##INFO=<ID=FLAGX,Number=0,Type=Flag,Description="A flag">\n')
    fh.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">\n')
    fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    srows = []
    for i, f in enumerate(inp):
        if rnd.random() < 0.3:
            continue
        pos, ref, alts = int(f[1]), f[3], f[4].split(",")
        if any(a.startswith("<") or "[" in a or "]" in a or a == "*" for a in alts):
            continue
        alts = list(alts)
        if i % 5 == 0 and len(ref) == 1:
            extra = [b for b in "ACGT" if b != ref and b not in alts]
            if extra:
                alts.append(extra[0])
        if i % 13 == 0:
            alts = alts[::-1]
        n = len(alts)
        info = ["AF=" + ",".join("%.3f" % rnd.random() for _ in range(n)), "AC=" + ",".join(str(rnd.randint(1, 99)) for _ in range(n))]
        if i % 3 == 0:
            info.append("AF_popmax=" + ",".join("%.3f" % rnd.random() for _ in range(n)))
        if i % 4 == 0:
            info.append("FLAGX")
        filt = "PASS" if i % 7 else "LowQual"
        srows.append((pos, "sub%d" % i if i % 6 else ".", ref, ",".join(alts), filt, ";".join(info)))
    for f in sv[:40:4]:
        srows.append((int(f[1]), "svx", f[3], f[4], "PASS", f[7]))
    for pos, ident, ref, alt, filt, info in sorted(srows):
        fh.write("21\t%d\t%s\t%s\t%s\t50\t%s\t%s\n" % (pos, ident, ref, alt, filt, info))
bgzip_tabix(p, "-p", "vcf")

# ------------------------------------------------------------ Phenotypes
# a phenotype GVF as the plugin builds from the variation database
prows = []
srcs = ["dbSNP", "ClinVar", "OMIM", "COSMIC", "HGMD-PUBLIC", "Cancer Gene Census", "GWAS catalog"]
for i, f in enumerate(inp):
    if i % 3:
        continue
    pos, ref = int(f[1]), f[3]
    end = pos + len(ref) - 1
    ident = f[2] if i % 4 else "rs%d" % (700000 + i)
    src = srcs[i % len(srcs)]
    typ = ["Variation", "Variation", "QTL", "StructuralVariation", "Variation", "SupportingStructuralVariation"][i % 6]
    ph = ["Disease %d (type, A)" % i, "Height+weight; %d" % i, "Trait %d" % i, "Pheno+%d+x" % i][i % 4]
    attrs = ['id=%s' % ident, 'phenotype="%s"' % ph]
    if i % 5 == 0:
        attrs.append('clinvar_clin_sig="pathogenic"')
        attrs.append('submitter_id="%d"' % i)
        attrs.append('submitter_name="Lab %d"' % (i % 4))
    if i % 7 == 0:
        attrs.append('source="attr src"')
        attrs.append('p_value="0.00%d"' % (i % 9 + 1))
    if i % 11 == 0:
        attrs.append('empty=')
    prows.append(("21", src.replace(" ", "_"), typ, pos, end, "+" if i % 2 else "-", "; ".join(attrs)))
for i, (gid, (n, st, en)) in enumerate(sorted(genes.items())):
    if i % 3:
        continue
    attrs = ['id=%s' % gid, 'phenotype="Gene disease %d, %s"' % (i, n or "x")]
    if i % 2:
        attrs.append('external_id="MIM:%d"' % (100000 + i))
    prows.append(("21", ["OMIM", "Orphanet", "DDG2P"][i % 3], "Gene", st, en, "+", "; ".join(attrs)))
for f in sv[::9]:
    info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
    if "END" in info:
        prows.append(("21", "dbVar", "StructuralVariation", int(f[1]), int(info["END"]), "+", 'id=%s; phenotype="SV pheno %s"' % (f[2], f[2])))
p = os.path.join(out, "phenotypes.gvf")
with open(p, "w") as fh:
    fh.write("##gvf-version 1.10\n")
    for c, src, typ, st, en, strand, attrs in sorted(prows, key=lambda x: (x[0], x[3])):
        fh.write("%s\t%s\t%s\t%d\t%d\t.\t%s\t.\t%s\n" % (c, src, typ, st, en, strand, attrs))
bgzip_tabix(p, "-p", "gff")
os.makedirs(os.path.join(out, "pheno_dir"), exist_ok=True)
for ext in (".gvf.gz", ".gvf.gz.tbi"):
    subprocess.check_call(["cp", p + ext[4:], os.path.join(out, "pheno_dir", "Phenotypes.pm_homo_sapiens_115_GRCh38" + ext)])

# --------------------------------------------------------------- FlagLRG
tver = {}
for l in gzip.open(os.path.join(td, "chr21.sorted.gff3.gz"), "rt"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or l.startswith("#"):
        continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if a.get("ID", "").startswith("transcript:") and "version" in a:
        tver[a["ID"][11:]] = a["version"]
p = os.path.join(out, "list_LRGs_transcripts_xrefs.txt")
with open(p, "w") as fh:
    fh.write("# Last modified: 26-12-2026@10:00:00\n")
    fh.write("# LRG\tHGNC_SYMBOL\tREFSEQ_GENOMIC\tLRG_TRANSCRIPT\tREFSEQ_TRANSCRIPT\tENSEMBL_TRANSCRIPT\tCCDS\n")
    for i, (tid, gid, st, en) in enumerate(all_trs):
        if i % 4:
            continue
        ver = tver.get(tid, "1")
        ens = "%s.%s" % (tid, ver) if i % 12 else "-"
        rs = "NM_%06d.%d" % (i, i % 3 + 1) if i % 3 else "-"
        sym = '"SYM%d"' % i if i % 10 == 0 else "SYM%d" % i
        fh.write("LRG_%d\t%s\tNG_%06d.1\tt%d\t%s\t%s\tCCDS%d.1\n" % (i, sym, i, i % 3 + 1, rs, ens, i))

# ----------------------------------------------------- DosageSensitivity
rows = ["#gene\tpHaplo\tpTriplo"]
for i, n in enumerate(names):
    if i % 3 == 0:
        continue
    ph = "%.6g" % (rnd.random()) if i % 7 else "0"
    pt = "\t%.6g" % (rnd.random()) if i % 5 else ""
    rows.append("%s\t%s%s" % (n, ph, pt))
p = os.path.join(out, "dosage.tsv")
with open(p, "w") as fh:
    fh.write("\n".join(rows) + "\n")
with gzip.open(p + ".gz", "wt") as fh:
    fh.write("\n".join(rows) + "\n")
# bgzipped with the real genes past the first block: PerlIO::gzip reads one member
with open(p + ".big", "w") as fh:
    fh.write(rows[0] + "\n")
    for i in range(6000):
        fh.write("FILLER%05d\t0.%05d\t0.5\n" % (i, i))
    fh.write("\n".join(rows[1:]) + "\n")
subprocess.check_call(["bgzip", "-f", p + ".big"])

# ---------------------------------------------------------------- Condel
cd = os.path.join(out, "condel_conf")
os.makedirs(os.path.join(cd, "methdist"), exist_ok=True)
with open(os.path.join(cd, "condel_SP.conf"), "w") as fh:
    fh.write("condel.dir='%s'\n" % os.path.abspath(cd))
    fh.write("cutoff.HumVar.sift='0.05'\ncutoff.HumVar.polyphen='0.5'\nmax.HumVar.sift='1'\nmax.HumVar.polyphen='1'\n")
for name in ("sift.data", "polyphen.data"):
    with open(os.path.join(cd, "methdist", name), "w") as fh:
        for k in range(1001):
            fh.write("%.3f\t%.3f\t%.3f\n" % (k / 1000, (k * 7 % 1000) / 1000, (k * 13 % 1000) / 1000))
os.makedirs(os.path.join(out, "condel_bad"), exist_ok=True)
with open(os.path.join(out, "condel_bad", "condel_SP.conf"), "w") as fh:
    fh.write("cutoff.HumVar.sift='0.05'\n")
os.makedirs(os.path.join(out, "condel_noconf"), exist_ok=True)

# ---------------------------------------------------------------- FATHMM
fd = os.path.join(out, "fathmm")
os.makedirs(fd, exist_ok=True)
with open(os.path.join(fd, "python2"), "w") as fh:
    fh.write('#!/bin/sh\nexec python3 "$@"\n')
os.chmod(os.path.join(fd, "python2"), 0o755)
with open(os.path.join(fd, "fathmm.py"), "w") as fh:
    fh.write("""import sys, zlib
rows = [l.split() for l in open(sys.argv[1]) if l.strip()]
with open(sys.argv[2], "w") as o:
    o.write("#No.\\tMutation\\tProtein ID\\tSubstitution\\tPrediction\\tScore\\tWarning\\n")
    for i, (prot, sub) in enumerate(rows):
        h = zlib.crc32((prot + sub).encode())
        if h % 5 == 0:
            continue
        pred = "DAMAGING" if h % 3 else "TOLERATED"
        o.write("%d\\t%s\\t%s\\t%s\\t%s\\t%.2f\\t\\n" % (i, "x", prot, sub, pred, (h % 1000) / 100.0 - 5))
""")

# ------------------------------------------------------- AncestralAllele
anc = bytearray(chr21[:40000000].encode())
for k in range(0, len(anc), 997):
    anc[k] = ord("ACGT"[k % 4])
for k in range(0, len(anc) - 300, 5000):
    anc[k:k + 300] = anc[k:k + 300].lower()
anc = anc.decode()
def write_fa(path, recs):
    with open(path, "w") as fh:
        for name, seq in recs:
            fh.write(">%s\n" % name)
            for k in range(0, len(seq), 60):
                fh.write(seq[k:k + 60] + "\n")
write_fa(os.path.join(out, "ancestral.fa"), [("__hidden:x:21:1:10:1", "N" * 10), ("ANCESTOR_for_chromosome:GRCh38:21:1:40000000:1", anc), ("plain", "ACGT")])
write_fa(os.path.join(out, "ancestral_chr.fa"), [("ANCESTOR_for_chromosome:GRCh38:chr21:1:40000000:1", anc)])
p = os.path.join(out, "ancestral_bgz.fa")
write_fa(p, [("ANCESTOR_for_chromosome:GRCh38:21:1:40000000:1", anc)])
subprocess.check_call(["bgzip", "-f", p])

# ------------------------------------------------------ TissueExpression
import sqlite3
p = os.path.join(out, "gtex.db")
if os.path.exists(p):
    os.remove(p)
db = sqlite3.connect(p)
db.execute("CREATE TABLE tissues (transcript TEXT, tissue TEXT, expression REAL)")
tnames = ["Whole Blood", "Brain - Cortex", "Liver", "Muscle Skeletal", "Lung"]
for i, (tid, gid, st, en) in enumerate(all_trs):
    if i % 3 == 0:
        continue
    for j, t in enumerate(tnames):
        if (i + j) % 4 == 0:
            continue
        v = [round(rnd.random() * 3, 4), 0.05, 2, 0.1][(i * j) % 4]
        db.execute("INSERT INTO tissues VALUES (?, ?, ?)", (tid, t, v))
db.commit()
db.close()

# ----------------------------------------------------------- RiboseqORFs
CODE = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for a1 in range(4):
    for a2 in range(4):
        for a3 in range(4):
            CODE[_b[a1] + _b[a2] + _b[a3]] = _aa[a1 * 16 + a2 * 4 + a3]
def trl(seq):
    pep = "".join(CODE.get(seq[k:k + 3], "X") for k in range(0, len(seq) - len(seq) % 3, 3))
    return pep[:-1] if pep.endswith("*") else pep
cds = {}
tr_strand = {}
for l in gzip.open(os.path.join(td, "chr21.sorted.gff3.gz"), "rt"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or l.startswith("#") or f[2] != "CDS":
        continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    tid = a.get("Parent", "")[11:]
    cds.setdefault(tid, []).append((int(f[3]), int(f[4])))
    tr_strand[tid] = f[6]
orfs = []
tr_gene = {t: g for t, g, _, _ in all_trs}
for i, tid in enumerate(sorted(cds)):
    if i % 6:
        continue
    blocks = sorted(cds[tid])
    strand = tr_strand[tid]
    if i % 12 == 0:
        # the whole CDS, every block
        segs = blocks
    else:
        # a 30-90 codon window of the first exon block as a single-block ORF
        b = blocks[0] if strand == "+" else blocks[-1]
        n = 3 * (10 + i % 20)
        if b[1] - b[0] + 1 < n:
            continue
        segs = [(b[0], b[0] + n - 1)] if strand == "+" else [(b[1] - n + 1, b[1])]
    sq = "".join(chr21[s0 - 1:e0].upper() for s0, e0 in segs)
    if strand == "-":
        sq = comp(sq)
    if len(sq) % 3:
        continue
    pep = trl(sq)
    st, en = segs[0][0] - 1, segs[-1][1]
    sizes = ",".join(str(e0 - s0 + 1) for s0, e0 in segs)
    starts = ",".join(str(s0 - 1 - st) for s0, e0 in segs)
    frames = ",".join("0" for _ in segs)
    others = tid if i % 4 else "%s,ENST99999999999" % tid
    orfs.append(("21", st, en, "c21riboseqorf%d" % i, "0", strand, st, en, "0", len(segs), sizes, starts, "ORF%d" % i,
                 "cmpl", "cmpl", frames, ["uORF", "lncRNA-ORF", "intORF"][i % 3], "G%d" % i, "G%d" % i, "protein_coding",
                 ["protein_coding", "lncRNA"][i % 2], pep, others, tr_gene.get(tid, "-"), "1", "Chen2020,Ji2015" if i % 2 else "Raj2016"))
# one ORF whose annotated sequence disagrees with its translation
if orfs:
    bad = list(orfs[1])
    bad[3] = "c21riboseqorf0bad"
    bad[21] = "M" + bad[21][1:] if not bad[21].startswith("M") else "W" + bad[21][1:]
    orfs.append(tuple(bad))
p = os.path.join(out, "riboseq_orfs.bed")
with open(p, "w") as fh:
    for o in sorted(orfs, key=lambda x: (x[1], x[2], x[3])):
        fh.write("\t".join(str(x) for x in o) + "\n")
bgzip_tabix(p, "-p", "bed")
if orfs:
    pos = bad[1] + 5
    with open(os.path.join(out, "riboseq_bad.vcf"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        r = chr21[pos - 1].upper()
        fh.write("21\t%d\tribobad\t%s\t%s\t.\t.\t.\n" % (pos, r, "A" if r != "A" else "G"))

# ---------------------------------------------------------------- PostGAP
cols = ["ld_snp_rsID", "chrom", "pos", "GRCh38_chrom", "GRCh38_pos", "gene_symbol", "gene_id", "disease_name",
        "disease_efo_id", "score", "r2", "gwas_pvalue", "gwas_pmid"]
rows = []
for k, f in enumerate(inp):
    if k % 3:
        continue
    pos = int(f[1])
    for j in range(1 + k % 4):
        g = names[(k + j) % len(names)]
        r = ["rs%d" % (1000 + k), "21", str(pos + 3), "21", str(pos), g, "ENSG%011d" % (k + j),
             ["asthma", "type 2 diabetes", "Crohn's disease"][j % 3], "EFO_%07d" % (j * 7 + 1),
             "%.6f" % rnd.random(), "%.2f" % rnd.random(), "%.1e" % (rnd.random() / 1e5), str(20000000 + k)]
        rows.append(r)
        if j == 1:
            rows.append(list(r))  # an exact duplicate: dropped
        if j == 2:
            r2 = list(r)
            r2[2] = str(pos + 9)  # differs only in an unselected column
            rows.append(r2)
rows.sort(key=lambda r: int(r[4]))
p = os.path.join(out, "postgap.txt")
with open(p, "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
bgzip_tabix(p, "-s", "4", "-b", "5", "-e", "5", "-c", "l")
p = os.path.join(out, "postgap_nohead.txt")
with open(p, "w") as fh:
    for r in rows:
        fh.write("\t".join(r) + "\n")
bgzip_tabix(p, "-s", "4", "-b", "5", "-e", "5")

# ---------------------------------------------------------- PolyPhen_SIFT
import hashlib, sqlite3, struct
def pred_matrix(n, analysis, salt):
    r = random.Random(salt)
    b = bytearray(b"VEP")
    for _ in range(n):
        for _ in range(20):
            if r.random() < 0.05:
                b += struct.pack("<H", 0xFFFF)
            else:
                b += struct.pack("<H", (r.randrange(4) << 14) | r.randrange(1001))
    return gzip.compress(bytes(b))
p = os.path.join(out, "homo_sapiens.PolyPhen_SIFT.db")
if os.path.exists(p):
    os.remove(p)
db = sqlite3.connect(p)
db.execute("CREATE TABLE meta(key, value, PRIMARY KEY (key, value))")
db.execute("INSERT INTO meta VALUES('assembly.default', 'GRCh38')")
db.execute("CREATE TABLE predictions(md5, analysis, matrix)")
for i, tid in enumerate(sorted(cds)):
    blocks = sorted(cds[tid])
    sq = "".join(chr21[s0 - 1:e0].upper() for s0, e0 in blocks)
    if tr_strand[tid] == "-":
        sq = comp(sq)
    pep = trl(sq)
    md5 = hashlib.md5(pep.encode()).hexdigest()
    if i % 7 == 3:
        continue
    for k, an in enumerate(["sift", "polyphen_humvar", "polyphen_humdiv"]):
        if (i + k) % 9 == 0:
            continue  # an analysis this translation has no matrix for
        db.execute("INSERT INTO predictions VALUES(?, ?, ?)", (md5, an, pred_matrix(len(pep), an, "%s%s" % (tid, an))))
db.execute("CREATE INDEX md5_idx ON predictions(md5)")
db.commit()
db.close()

# ---------------------------------------------------------------- LocalID
import shutil
for p in ["localid.sqlite3", "homo_sapiens_115_GRCh38.variant_ids.sqlite3"]:
    if os.path.exists(os.path.join(out, p)):
        os.remove(os.path.join(out, p))
db = sqlite3.connect(os.path.join(out, "localid.sqlite3"))
db.execute("CREATE TABLE ids(id, chr, start, end, alleles, strand)")
ids = []
for k, f in enumerate(inp):
    if k % 5 or any(c not in "ACGT" for c in f[3] + f[4].replace(",", "")):
        continue
    pos, ref, alt = int(f[1]), f[3], f[4].split(",")[0]
    i = "rsL%d" % k
    ids.append(i)
    # the cache's coordinates and alleles (insertions as start = end + 1)
    if len(ref) == len(alt) == 1:
        db.execute("INSERT INTO ids VALUES(?,?,?,?,?,?)", (i, "21", str(pos), str(pos), "%s/%s" % (ref, alt), "1"))
    elif len(ref) == 1 and alt.startswith(ref):
        db.execute("INSERT INTO ids VALUES(?,?,?,?,?,?)", (i, "21", str(pos + 1), str(pos), "-/%s" % alt[1:], "1"))
    else:
        db.execute("INSERT INTO ids VALUES(?,?,?,?,?,?)", (i, "21", str(pos), str(pos + len(ref) - 1), "%s/%s" % (ref, alt), "1"))
    if k % 4 == 0:
        # a second mapping
        db.execute("INSERT INTO ids VALUES(?,?,?,?,?,?)", (i, "21", str(pos + 1000), str(pos + 1000), "N/%s" % alt[0], "1"))
    if k % 7 == 0:
        # a reverse-strand mapping
        db.execute("INSERT INTO ids VALUES(?,?,?,?,?,?)", (i + "r", "21", str(pos), str(pos), "%s/%s" % (comp(ref[0]), comp(alt[0])), "-1"))
        ids.append(i + "r")
db.execute("CREATE INDEX id_idx ON ids(id)")
db.commit()
db.close()
shutil.copy(os.path.join(out, "localid.sqlite3"), os.path.join(out, "homo_sapiens_115_GRCh38.variant_ids.sqlite3"))
with open(os.path.join(out, "localid_ids.txt"), "w") as fh:
    for n, i in enumerate(ids):
        if n % 11 == 5:
            fh.write("rsNOTHERE%d\n" % n)
        if n % 13 == 6:
            fh.write("\n")
        fh.write((" %s \n" % i) if n % 9 == 0 else (i + "\n"))
    fh.write("rsNOTHERE0\n")
# real ids from the human test cache (LocalID create_db from_cache=1)
cv = gzip.open(os.path.join(td, "hcache/homo_sapiens/115_GRCh38/21/all_vars.gz"), "rt")
cache_ids = []
for n, l in enumerate(cv):
    if n % 50000 == 7:
        cache_ids.append(l.split("\t")[1])
    if len(cache_ids) >= 150:
        break
with open(os.path.join(out, "localid_cache_ids.txt"), "w") as fh:
    fh.write("\n".join(cache_ids + ["rsNOTHERE1"]) + "\n")
with open(os.path.join(out, "input_hgvs.txt"), "w") as fh:
    fh.write("ENST00000400566.5:c.100A>G\n")
with open(os.path.join(out, "input_spdi.txt"), "w") as fh:
    fh.write("NC_000021.9:5025531:G:C\n")
with open(os.path.join(out, "input_caid.txt"), "w") as fh:
    fh.write("CA000001\n")

# ---------------------------------------------------------------- mutfunc
def a8(r, missing=0.6):
    if r.random() < missing:
        v = "10000000"
    else:
        v = "%.3f" % (r.uniform(-5, 8))
    pad = b"\0" if r.random() < 0.3 else b" "
    return v.encode().ljust(8, pad)[:8]
def mf_matrix(n, item, salt):
    r = random.Random(salt)
    b = bytearray()
    for _ in range(n):
        for _ in range(20):
            if item == "motif":
                elm = r.choice(["undefined"] * 6 + ["LIG_SH3_3", "MOD_CK2_1", "DOC_WW_Pin1_4"])
                pad = b"\0" if r.random() < 0.5 else b" "
                b += elm.encode().ljust(24, pad)
                b += struct.pack("<H", r.choice([0, 1] + [0xFFFF] * 4))
            else:
                if item == "int":
                    b += struct.pack("<H", r.choice([0, 1, 2, 0xFFFF]))
                for _ in range(5):
                    b += a8(r)
    return gzip.compress(bytes(b))
p = os.path.join(out, "mutfunc.db")
if os.path.exists(p):
    os.remove(p)
db = sqlite3.connect(p)
db.execute("CREATE TABLE consequences(species, md5, item, matrix)")
for i, tid in enumerate(sorted(cds)):
    if i % 8:
        continue
    blocks = sorted(cds[tid])
    sq = "".join(chr21[s0 - 1:e0].upper() for s0, e0 in blocks)
    if tr_strand[tid] == "-":
        sq = comp(sq)
    pep = trl(sq)
    md5 = hashlib.md5(pep.encode()).hexdigest()
    for k, item in enumerate(["motif", "int", "mod", "exp"]):
        if (i + k) % 5 == 0:
            continue
        # the last positions are left out of some matrices
        n = len(pep) - (3 if (i + k) % 7 == 0 else 0)
        db.execute("INSERT INTO consequences VALUES(?,?,?,?)", ("homo_sapiens", md5, item, mf_matrix(n, item, tid + item)))
    if i % 80 == 0:
        db.execute("INSERT INTO consequences VALUES(?,?,?,?)", ("mus_musculus", md5, "mod", mf_matrix(len(pep), "mod", tid + "mm")))
db.execute("CREATE INDEX md5_idx ON consequences(md5)")
db.commit()
db.close()

# -------------------------------------------------------------------- LoF
# LOFTEE's splice models come from a VEP_plugins/loftee checkout
lp = os.path.join(out, "loftee")
src = os.environ.get("VEP_PLUGINS")
if os.path.exists(os.path.join(lp, ".done")) and not os.environ.get("REDO_LOF"):
    # rebuilt only on request (REDO_LOF=1): runs in progress read these files
    print("LoF data present: kept (REDO_LOF=1 rebuilds it)")
elif src and os.path.isdir(os.path.join(src, "splice_data")):
    shutil.rmtree(lp, ignore_errors=True)
    os.makedirs(lp)
    for d in ["splice_data", "maxEntScan"]:
        shutil.copytree(os.path.join(src, d), os.path.join(lp, d))
    # GERP scores over the coding exons (with flanks), zoom levels included
    import pyBigWig
    r = random.Random(77)
    ivs = []
    for tid in sorted(cds):
        for s0, e0 in cds[tid]:
            ivs.append((max(1, s0 - 300), e0 + 300))
    ivs.sort()
    merged = []
    for a, b in ivs:
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    bw = pyBigWig.open(os.path.join(lp, "gerp.bw"), "w")
    bw.addHeader([("21", len(chr21))])
    for a, b in merged:
        starts, ends, vals = [], [], []
        p0 = a - 1
        while p0 < b:
            step = r.choice([1, 1, 1, 3, 7])
            q = min(b, p0 + step)
            if r.random() > 0.05:  # a few gaps
                starts.append(p0); ends.append(q); vals.append(round(r.uniform(-8, 6), 2))
            p0 = q
        bw.addEntries(["21"] * len(starts), starts, ends=ends, values=vals)
    bw.close()
    shutil.copy(os.path.join(lp, "gerp.bw"), os.path.join(lp, "gerp_conservation_scores.homo_sapiens.GRCh38.bw"))
    # the same scores without zoom levels
    bw = pyBigWig.open(os.path.join(lp, "gerp_nozoom.bw"), "w")
    bw.addHeader([("21", len(chr21))], maxZooms=0)
    r2 = random.Random(77)
    for a, b in merged:
        starts, ends, vals = [], [], []
        p0 = a - 1
        while p0 < b:
            step = r2.choice([1, 1, 1, 3, 7])
            q = min(b, p0 + step)
            if r2.random() > 0.05:
                starts.append(p0); ends.append(q); vals.append(round(r2.uniform(-8, 6), 2))
            p0 = q
        bw.addEntries(["21"] * len(starts), starts, ends=ends, values=vals)
    bw.close()
    # PhyloCSF exon summaries
    p = os.path.join(lp, "phylocsf.sql")
    if os.path.exists(p):
        os.remove(p)
    db = sqlite3.connect(p)
    db.execute("CREATE TABLE phylocsf_summary(transcript TEXT, exon INTEGER, corresponding_orf_score REAL, max_score REAL, max_frame INTEGER)")
    for i, tid in enumerate(sorted(cds)):
        if i % 4 == 3:
            continue
        for e in range(1, 40):
            if (i + e) % 5 == 0:
                continue
            db.execute("INSERT INTO phylocsf_summary VALUES(?,?,?,?,?)", (tid, e, round(r.uniform(-30, 40), 3), round(r.uniform(-10, 60), 3), r.randrange(3)))
    db.commit()
    db.close()
    # human ancestor: chr21 with ancestral changes, named as the input names it
    anc = bytearray(chr21[:48000000].encode())
    for k in range(0, len(anc), 37):
        if anc[k] in b"ACGTacgt" and r.random() < 0.5:
            anc[k] = ord(r.choice("ACGT"))
    with open(os.path.join(lp, "human_ancestor.fa"), "w") as fh:
        fh.write(">21\n")
        for k in range(0, len(anc), 60):
            fh.write(anc[k:k + 60].decode() + "\n")
    subprocess.check_call(["bgzip", "-f", os.path.join(lp, "human_ancestor.fa")])
    subprocess.check_call(["samtools", "faidx", os.path.join(lp, "human_ancestor.fa.gz")])
    # variants around the splice sites and in the CDS of coding transcripts
    tex = {}
    for l in gzip.open(os.path.join(td, "chr21.sorted.gff3.gz"), "rt"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or l.startswith("#") or f[2] != "exon":
            continue
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        tex.setdefault(a.get("Parent", "")[11:], []).append((int(f[3]), int(f[4])))
    rv = random.Random(91)
    recs = set()
    def snv(pos):
        b = chr21[pos - 1].upper()
        if b in "ACGT":
            recs.add((pos, b, rv.choice([x for x in "ACGT" if x != b])))
    def dele(pos, n):
        r0 = chr21[pos - 1:pos + n].upper()
        if set(r0) <= set("ACGT"):
            recs.add((pos, r0, r0[0]))
    def ins(pos, n):
        r0 = chr21[pos - 1].upper()
        if r0 in "ACGT":
            recs.add((pos, r0, r0 + "".join(rv.choice("ACGT") for _ in range(n))))
    coding = [t for t in sorted(cds) if t in tex and len(tex[t]) > 1]
    for k, tid in enumerate(coding):
        if k % 15:
            continue
        ex = sorted(tex[tid])
        for j in rv.sample(range(len(ex) - 1), min(2, len(ex) - 1)):
            i_s, i_e = ex[j][1] + 1, ex[j + 1][0] - 1
            for d in rv.sample(range(-4, 10), 5):
                snv(i_s + d)
            for d in rv.sample(range(-22, 5), 6):
                snv(i_e + d)
            dele(i_s + rv.randint(-4, 3), rv.randint(1, 3))
            dele(i_e + rv.randint(-6, 2), rv.randint(1, 4))
            ins(i_s + rv.randint(-3, 4), rv.randint(1, 3))
            ins(i_e + rv.randint(-5, 2), rv.randint(1, 2))
            # exonic, upstream of the donor (de novo donors)
            for _ in range(3):
                snv(ex[j][1] - rv.randint(1, 120))
            snv(ex[j + 1][0] + rv.randint(1, 60))
        for s0, e0 in rv.sample(cds[tid], min(2, len(cds[tid]))):
            for _ in range(3):
                snv(rv.randint(s0, e0))
            dele(rv.randint(s0, e0), rv.choice([1, 2, 4]))
            ins(rv.randint(s0, e0), rv.choice([1, 2]))
    recs = sorted(recs)
    with open(os.path.join(out, "lof_input.vcf"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for n, (pos, r0, a0) in enumerate(recs):
            fh.write("21\t%d\tlof%d\t%s\t%s\t.\t.\t.\n" % (pos, n, r0, a0))
        # a multi-allelic deletion and a spanning-deletion allele
        p0 = recs[len(recs) // 2][0]
        fh.write("21\t%d\tlofm\t%s\t%s,%s\t.\t.\t.\n" % (p0 + 1, chr21[p0:p0 + 3].upper(), chr21[p0].upper(), chr21[p0:p0 + 2].upper()))
    print("LoF input:", len(recs), "variants")
    open(os.path.join(lp, ".done"), "w").close()
else:
    print("VEP_PLUGINS not set (or no LOFTEE data in it): skipping LoF data")

# ---------------------------------------------------------------- DeNovo
with open(os.path.join(out, "denovo_trio.ped"), "w") as fh:
    fh.write("FAM1\tS1\tS2\tS3\t1\t2\nFAM1\tS2\t0\t0\t1\t1\nFAM1  S3 0 0\t2\n")
with open(os.path.join(out, "denovo_two.ped"), "w") as fh:
    fh.write("FAM1 S1 S2 0 1 2\nFAM1 S2 0 0 1 1\nFAM2 S3 0 0 2 1\n")
with open(os.path.join(out, "denovo_bad.ped"), "w") as fh:
    fh.write("FAM1 S1 S2 S3 1\nFAM1 S2 0 0\n")
with open(os.path.join(out, "denovo_partial.ped"), "w") as fh:
    fh.write("FAM1 S1 S2 S3 1 2\n")

# ----------------------------------------------------------- MechPredict
rm = random.Random(55)
with open(os.path.join(out, "mechpredict.tsv"), "w") as fh:
    fh.write("gene uniprot_id pDN pGOF pLOF\n")
    for k, n in enumerate(names):
        if k % 3 == 2:
            continue
        vals = [("%.4f" % rm.random()) for _ in range(3)]
        if k % 17 == 5:
            vals = vals[:1]
        fh.write("%s\tP%05d\t%s\n" % (n, k, "\t".join(vals)))

# --------------------------------------------------------- UTRAnnotator
# variants in the 5' UTRs of coding transcripts (ATGs and stop codons
# hit on purpose), and a uORF evidence file over some of their ATGs
uex = {}
for l in gzip.open(os.path.join(td, "chr21.sorted.gff3.gz"), "rt"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9 or l.startswith("#") or f[2] != "exon":
        continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    uex.setdefault(a.get("Parent", "")[11:], []).append((int(f[3]), int(f[4])))
ru = random.Random(123)
urecs = set()
evid = set()
def u_snv(pos):
    b = chr21[pos - 1].upper()
    if b in "ACGT":
        urecs.add((pos, b, ru.choice([x for x in "ACGT" if x != b])))
def u_del(pos, n):
    r0 = chr21[pos - 1:pos + n].upper()
    if len(r0) == n + 1 and set(r0) <= set("ACGT"):
        urecs.add((pos, r0, r0[0]))
def u_ins(pos, n):
    r0 = chr21[pos - 1].upper()
    if r0 in "ACGT":
        urecs.add((pos, r0, r0 + "".join(ru.choice("ACGT") for _ in range(n))))
for k, tid in enumerate(sorted(cds)):
    if k % 3 or tid not in uex:
        continue
    strand = tr_strand[tid]
    cs, ce = min(s0 for s0, _ in cds[tid]), max(e0 for _, e0 in cds[tid])
    # 5' UTR genomic positions in transcript order
    ex = sorted(uex[tid], reverse=(strand == "-"))
    pos = []
    for s0, e0 in ex:
        rng = range(s0, e0 + 1) if strand == "+" else range(e0, s0 - 1, -1)
        for q in rng:
            if (strand == "+" and q < cs) or (strand == "-" and q > ce):
                pos.append(q)
    if len(pos) < 6:
        continue
    seq = "".join(chr21[q - 1].upper() for q in pos)
    if strand == "-":
        seq = "".join({"A": "T", "C": "G", "G": "C", "T": "A"}.get(c, "N") for c in seq)
    for i in range(len(seq) - 2):
        cod = seq[i:i + 3]
        if cod == "ATG" or cod in ("TAA", "TAG", "TGA"):
            if cod == "ATG" and ru.random() < 0.5:
                evid.add((pos[i], tid))
            if ru.random() < 0.6:
                j = i + ru.randint(0, 2)
                u_snv(pos[j])
            if ru.random() < 0.2:
                lo = min(pos[i], pos[i + 2])
                u_del(lo - ru.randint(1, 2), ru.choice([1, 2, 3, 4]))
            if ru.random() < 0.15:
                u_ins(min(pos[i], pos[i + 2]) + ru.randint(-1, 2), ru.choice([1, 2, 3]))
    # creating ATGs: an "AT" or "TG" or "A.G" one change away
    for i in range(len(seq) - 2):
        if (seq[i:i + 2] == "AT" or seq[i + 1:i + 3] == "TG") and ru.random() < 0.08:
            u_snv(pos[i + 2] if seq[i:i + 2] == "AT" else pos[i])
    for _ in range(4):
        q = ru.choice(pos)
        r = ru.random()
        if r < 0.5:
            u_snv(q)
        elif r < 0.75:
            u_del(q, ru.choice([1, 2, 3, 5, 9]))
        else:
            u_ins(q, ru.choice([1, 2, 3, 4, 6]))
urecs = sorted(urecs)
with open(os.path.join(out, "utr_input.vcf"), "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for n, (pos, r0, a0) in enumerate(urecs):
        fh.write("21\t%d\tutr%d\t%s\t%s\t.\t.\t.\n" % (pos, n, r0, a0))
    # a multi-allelic SNV/deletion and an SV over a 5' UTR
    p0 = urecs[len(urecs) // 3][0]
    fh.write("21\t%d\tutrm\t%s\t%s,%s\t.\t.\t.\n" % (p0, chr21[p0 - 1:p0 + 1].upper(), chr21[p0 - 1].upper(), "A" + chr21[p0].upper() if chr21[p0 - 1].upper() != "A" else "C" + chr21[p0].upper()))
with open(os.path.join(out, "utr_sv.vcf"), "w") as fh:
    fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    for n, (pos, r0, a0) in enumerate(urecs[::40]):
        fh.write("21\t%d\tutrsv%d\t%s\t<DEL>\t.\t.\tSVTYPE=DEL;END=%d\n" % (pos, n, chr21[pos - 1].upper(), pos + 1 + n % 7))
        fh.write("21\t%d\tutrdup%d\t%s\t<DUP>\t.\t.\tSVTYPE=DUP;END=%d\n" % (pos, n, chr21[pos - 1].upper(), pos + 3))
with open(os.path.join(out, "uorf_starts.txt"), "w") as fh:
    fh.write("chr\tpos\tgene\tstrand\ttype\tstop_pos\n")
    for q, tid in sorted(evid):
        fh.write("chr21\t%d\t%s\t%s\tuORF\t%d\n" % (q, tid, tr_strand[tid], q + 30))
with open(os.path.join(out, "uorf_bad.txt"), "w") as fh:
    fh.write("chr\tpos\tgene\tstrand\ttype\tstop_pos\nchr21\t12x\tG\t+\tuORF\t1\n")
with open(os.path.join(out, "uorf_badchr.txt"), "w") as fh:
    fh.write("chr\tpos\tgene\tstrand\ttype\tstop_pos\n21\t100\tG\t+\tuORF\t1\n")
print("UTRAnnotator input:", len(urecs), "variants,", len(evid), "uORF starts")

# ---------------------------------------------------------- Conservation
# the LoF GERP scores under a "chr21" chromosome name
if os.path.exists(os.path.join(out, "loftee", "gerp.bw")):
    import pyBigWig
    b = pyBigWig.open(os.path.join(out, "loftee", "gerp.bw"))
    o = pyBigWig.open(os.path.join(out, "cons_chr21.bw"), "w")
    o.addHeader([("chr21", b.chroms()["21"])])
    iv = b.intervals("21")
    o.addEntries(["chr21"] * len(iv), [x[0] for x in iv], ends=[x[1] for x in iv], values=[x[2] for x in iv])
    o.close()

print("plugin test data in", out)
