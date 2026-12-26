"""Generate a synthetic VCF that stress-tests consequence edge cases.

Usage: python3 make_synthetic.py genome.fa annotation.gff3.gz out.vcf [seed]
Positions are drawn (a) uniformly, (b) within +-20bp of exon boundaries,
(c) within +-6bp of CDS start/stop codons. Alleles: SNVs, MNVs, deletions,
insertions, delins and multi-allelic records.
"""
import gzip, random, sys

fa, gff, out = sys.argv[1:4]
random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 42)

seqs, name, buf = {}, None, []
for line in open(fa):
    if line.startswith('>'):
        if name: seqs[name] = ''.join(buf)
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip().upper())
seqs[name] = ''.join(buf)

exon_edges, cds_by_tx = [], {}
for line in gzip.open(gff, 'rt'):
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9: continue
    if f[2] == 'exon':
        exon_edges += [(f[0], int(f[3])), (f[0], int(f[4]))]
    elif f[2] == 'CDS':
        tx = [a for a in f[8].split(';') if a.startswith('Parent=')][0]
        s, e = cds_by_tx.get(tx, (f[0], 10**12, 0))[1:]
        cds_by_tx[tx] = (f[0], min(s, int(f[3])), max(e, int(f[4])))
cds_edges = [(c, p) for c, s, e in cds_by_tx.values() for p in (s, e)]

BASES = 'ACGT'
def rand_seq(n): return ''.join(random.choice(BASES) for _ in range(n))

def make_alt(ref_seq, pos, chrom):
    r = random.random()
    s = seqs[chrom]
    if r < 0.45:   # SNV
        ref = s[pos-1]; return pos, ref, [random.choice([b for b in BASES if b != ref])]
    if r < 0.50:   # MNV
        n = random.randint(2, 3); ref = s[pos-1:pos-1+n]
        return pos, ref, [''.join(random.choice([b for b in BASES if b != c]) for c in ref)]
    if r < 0.72:   # deletion
        n = random.choice([1, 1, 1, 2, 3, 3, 4, 5, 6, 9, 12, 25])
        ref = s[pos-1:pos+n]; return pos, ref, [ref[0]]
    if r < 0.92:   # insertion (sometimes a duplication of downstream sequence)
        n = random.choice([1, 1, 1, 2, 3, 3, 4, 6, 9])
        ins = s[pos:pos+n] if random.random() < 0.4 else rand_seq(n)
        ref = s[pos-1]; return pos, ref, [ref + ins]
    if r < 0.96:   # delins
        n = random.randint(2, 6); ref = s[pos-1:pos-1+n]
        return pos, ref, [rand_seq(random.randint(1, 8))]
    # multi-allelic indel/snv mix sharing first base
    ref = s[pos-1:pos+2]
    return pos, ref, [ref[0], ref[0] + rand_seq(2) + ref[1:], ref[0] + random.choice(BASES) + ref[2]]

records = set()
chrom = next(iter(seqs))
L = len(seqs[chrom])
def add(c, p):
    if p < 2 or p > L - 40: return
    pos, ref, alts = make_alt(None, p, c)
    if 'N' in ref or any('N' in a for a in alts): return
    alts = [a for a in dict.fromkeys(alts) if a != ref]
    if not alts: return
    records.add((c, pos, ref, ','.join(alts)))

for _ in range(8000):
    add(chrom, random.randint(1, L))
for _ in range(14000):
    c, p = random.choice(exon_edges); add(c, p + random.randint(-20, 20))
for _ in range(6000):
    c, p = random.choice(cds_edges); add(c, p + random.randint(-6, 6))

with open(out, 'w') as o:
    o.write('##fileformat=VCFv4.2\n##contig=<ID=%s,length=%d>\n' % (chrom, L))
    o.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for i, (c, p, r, a) in enumerate(sorted(records, key=lambda x: (x[1], x[2], x[3]))):
        o.write('%s\t%d\tsyn%d\t%s\t%s\t.\t.\t.\n' % (c, p, i, r, a))
print(len(records), 'records')
