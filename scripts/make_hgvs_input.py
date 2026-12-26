#!/usr/bin/env python3
"""HGVS test input for the database-mode matrix.

Arguments: a VEP tab output made with --hgvs --symbol (of yeast/db1k.vcf),
the input VCF and the genome FASTA. Takes every 9th distinct HGVSc/HGVSp
the run wrote, genomic notations from the VCF, the same changes named by
gene symbol, and malformed or mismatching notations for each error path."""
import re
import sys

out_file, vcf, fasta = sys.argv[1:4]
hg, symbols = set(), {}
for l in open(out_file):
    if l.startswith("#"):
        continue
    f = l.rstrip("\n").split("\t")
    ex = dict(kv.split("=", 1) for kv in f[13].split(";") if "=" in kv)
    for k in ("HGVSc", "HGVSp"):
        if k in ex:
            hg.add(ex[k])
    if "SYMBOL" in ex and f[4] != "-":
        symbols[f[4]] = ex["SYMBOL"]
hg = sorted(hg)
out = hg[::9]
# by gene symbol (c. through the gene's transcripts, p. through UniProt or the gene)
for h in hg[3::40]:
    ref, rest = h.split(":", 1)
    gene = ref.replace("_mRNA", "").replace("_ncRNA", "")
    sym = next((s for t, s in symbols.items() if t.startswith(gene + "_")), None)
    if sym:
        out.append(f"{sym}:{rest}")
seqs, name = {}, None
for l in open(fasta):
    if l.startswith(">"):
        name = l[1:].split()[0]
        seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}
n = 0
for l in open(vcf):
    if l.startswith("#"):
        continue
    n += 1
    if n % 25:
        continue
    c, p, _, r, a = l.split("\t")[:5]
    p = int(p)
    a = a.split(",")[0]
    if len(r) == 1 and len(a) == 1:
        out.append(f"{c}:g.{p}{r}>{a}")
    elif len(r) > len(a) and r.startswith(a):
        d = len(r) - len(a)
        out.append(f"{c}:g.{p+1}_{p+d}del" if d > 1 else f"{c}:g.{p+1}del")
    elif len(a) > len(r) and a.startswith(r):
        out.append(f"{c}:g.{p}_{p+1}ins{a[len(r):]}")
s = seqs["I"]
out += [
    f"BK006935.2:g.2001{s[2000]}>{'A' if s[2000] != 'A' else 'C'}",
    f"I:g.2001_2003inv", f"I:g.2001_2003dup", f"I:g.2001_2004delinsTT", f"I:g.2001{s[2000]}=",
    f"I:g.2001{'A' if s[2000] != 'A' else 'C'}>G", "I:g.2001_9000del", "chrZ:g.100A>T", "I:g.100A>T(p.=)",
    "I:g.100[3]", "I:g.(?_100)_(200_?)del", "I:g.100_101ins(10)", "I:g.100_101ins5", "I:g.100T>A(foo)",
    "nothing_here", "YAL001C_mRNA:c.100X>Y", "YAL001C_mRNA:c.-5C>T", "YAL001C_mRNA:c.*20G>A",
    "YAL001C_mRNA:c.99999A>G", "NOT_A_TX:c.100A>G", "YAL001C_mRNA:r.100a>g", "YAL001C:p.Lys72fs",
    "YAL001C:p.Lys72Glu", "YAL001C:p.K72E", "YAL001C:p.Met1=", "YAL001C:p.Met1Leu", "YAL001C:p.Met1del",
    "YAL001C:p.Met1_Asn2del", "YAL001C:p.99999Glu", "YAL001C:p.Met1Ter", "YAL001C:p.Met1*", "YAL001C:p.Met1Xyz",
    "NOTAGENE:p.Met1Leu", "TFC3:p.Met1Leu", "P34111:p.Met1Leu", "TFC3_YEAST:p.Met1Leu",
]
print("\n".join(out))
