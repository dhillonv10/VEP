"""Write the variants of a VCF in VEP's default ("ensembl") and region input
formats, on random strands, for parity tests of those parsers.

Usage: python3 make_formats.py in.vcf out.ensembl.txt out.region.txt [n] [seed]
"""
import random, sys

src, ens, reg = sys.argv[1:4]
n = int(sys.argv[4]) if len(sys.argv) > 4 else 600
random.seed(int(sys.argv[5]) if len(sys.argv) > 5 else 3)
comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
rc = lambda s: s.translate(comp)[::-1] if s != '-' else '-'
recs = []
for line in open(src):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    chrom, pos, vid, ref, alts = f[0], int(f[1]), f[2], f[3], f[4].split(',')
    if any(c in f[4] for c in '<[]*.'):
        continue
    # strip the shared anchor base, as VEP's VCF parser does
    if all(a[0] == ref[0] for a in alts) and all(len(a) != len(ref) for a in alts):
        ref, alts, pos = ref[1:] or '-', [a[1:] or '-' for a in alts], pos + 1
    end = pos + (len(ref) if ref != '-' else 0) - 1
    recs.append((chrom, pos, end, ref, alts, vid))
random.shuffle(recs)
recs = sorted(recs[:n], key=lambda r: r[1])
with open(ens, 'w') as e, open(reg, 'w') as r:
    for chrom, s, t, ref, alts, vid in recs:
        strand = random.choice(['+', '-', '1', '-1'])
        neg = strand in ('-', '-1')
        al = [ref] + alts
        if neg:
            al = [rc(a) for a in al]
        e.write(f"{chrom}\t{s}\t{t}\t{'/'.join(al)}\t{strand}\t{vid}\n")
        if len(alts) == 1:
            st = -1 if neg else 1
            r.write(f"{chrom}:{s}-{t}:{st}/{al[1]}\n")
