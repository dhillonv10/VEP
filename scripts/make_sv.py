"""Generate a structural-variant VCF for parity tests on chr21.

Usage: python3 make_sv.py genome.fa annotation.gff3.gz out.vcf [seed]

SVs are placed relative to transcripts and exons: whole-transcript
deletions/duplications, partial overlaps of either end, exonic and intronic
events, upstream/downstream and intergenic ones; with symbolic ALTs (DEL,
DUP, DUP:TANDEM, INV, INS, INS:ME:ALU, CNV, CN0, CN3), breakends in the four
VCF orientations, and sequence-resolved long REF/ALT records.
"""
import gzip, random, sys

fa, gff, out = sys.argv[1:4]
random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 7)

seq = []
for line in open(fa):
    if not line.startswith('>'):
        seq.append(line.strip().upper())
seq = ''.join(seq)
L = len(seq)

tx = {}
exons = []
for line in gzip.open(gff, 'rt'):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    if len(f) < 9:
        continue
    attrs = dict(a.split('=', 1) for a in f[8].split(';') if '=' in a)
    if f[2] in ('mRNA', 'transcript', 'lnc_RNA', 'ncRNA', 'pseudogenic_transcript', 'miRNA', 'snRNA'):
        tx[attrs.get('ID')] = (int(f[3]), int(f[4]))
    elif f[2] == 'exon':
        exons.append((int(f[3]), int(f[4])))

txs = list(tx.values())
recs = []
n = 0


def ref(p):
    return seq[p - 1]


def add(pos, alt, info, rlen=None):
    global n
    n += 1
    r = ref(pos) if rlen is None else seq[pos - 1:pos - 1 + rlen]
    recs.append((pos, f'sv{n}', r, alt, info))


SYM = ['<DEL>', '<DUP>', '<DUP:TANDEM>', '<INV>', '<CNV>', '<CN0>', '<CN3>']
SVT = {'<DEL>': 'DEL', '<DUP>': 'DUP', '<DUP:TANDEM>': 'DUP', '<INV>': 'INV', '<CNV>': 'CNV', '<CN0>': 'CNV', '<CN3>': 'CNV'}

for _ in range(120):
    s, e = random.choice(txs)
    kind = random.choice(['whole', 'left', 'right', 'inside', 'up', 'down'])
    span = e - s
    if kind == 'whole':
        a, b = s - random.randint(0, 2000), e + random.randint(0, 2000)
    elif kind == 'left':
        a, b = s - random.randint(10, 3000), s + random.randint(1, max(2, span // 2))
    elif kind == 'right':
        a, b = e - random.randint(1, max(2, span // 2)), e + random.randint(10, 3000)
    elif kind == 'inside':
        a = random.randint(s, e)
        b = min(e, a + random.randint(50, 5000))
    elif kind == 'up':
        a = s - random.randint(100, 6000)
        b = a + random.randint(50, 800)
    else:
        a = e + random.randint(100, 6000)
        b = a + random.randint(50, 800)
    a, b = max(2, a), min(L - 2, b)
    if b <= a:
        b = a + 60
    alt = random.choice(SYM)
    info = f'SVTYPE={SVT[alt]};END={b}'
    if random.random() < 0.3:
        info += f';SVLEN={-(b - a) if SVT[alt] == "DEL" else b - a}'
    if random.random() < 0.3:
        info += ';CIPOS=-10,10;CIEND=-20,20'
    add(a, alt, info)

# exon-level events
for _ in range(60):
    s, e = random.choice(exons)
    a = s - random.randint(-20, 200)
    b = e + random.randint(-20, 200)
    a, b = max(2, a), min(L - 2, b)
    if b <= a:
        b = a + 51
    alt = random.choice(['<DEL>', '<DUP>', '<INV>'])
    add(a, alt, f'SVTYPE={SVT[alt]};END={b}')

# insertions
for _ in range(30):
    s, e = random.choice(exons + txs)
    p = random.randint(s, e)
    alt = random.choice(['<INS>', '<INS:ME:ALU>', '<INS:ME:LINE1>'])
    info = 'SVTYPE=INS;END=%d' % p
    if random.random() < 0.5:
        info += ';SVLEN=%d' % random.randint(50, 6000)
    add(p, alt, info)

# breakends
for _ in range(30):
    s, e = random.choice(txs)
    p = random.randint(s, e)
    q = random.randint(1000, L - 1000)
    b = ref(p)
    form = random.choice([f'{b}[21:{q}[', f'{b}]21:{q}]', f']21:{q}]{b}', f'[21:{q}[{b}'])
    add(p, form, 'SVTYPE=BND')

# sequence-resolved long alleles (no SVTYPE)
for _ in range(25):
    s, e = random.choice(exons)
    p = random.randint(max(2, s - 100), e)
    ln = random.randint(51, 400)
    if random.random() < 0.5:
        add(p, ref(p), '.', rlen=ln + 1)
    else:
        ins = ''.join(random.choice('ACGT') for _ in range(ln))
        add(p, ref(p) + ins, '.')

# intergenic and very large
add(5_100_000, '<DEL>', 'SVTYPE=DEL;END=5101000')
add(10_000_000, '<DUP>', 'SVTYPE=DUP;END=25000000')
add(30_000_000, '<DEL>', 'SVTYPE=DEL;END=30000300;SVLEN=-300')

recs.sort()
with open(out, 'w') as o:
    o.write('##fileformat=VCFv4.2\n')
    for k, d in [('SVTYPE', 'Type of structural variant'), ('END', 'End position'), ('SVLEN', 'SV length'), ('CIPOS', 'CI around POS'), ('CIEND', 'CI around END')]:
        num = '2' if k.startswith('CI') else '1'
        typ = 'String' if k == 'SVTYPE' else 'Integer'
        o.write(f'##INFO=<ID={k},Number={num},Type={typ},Description="{d}">\n')
    o.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for pos, i, r, a, info in recs:
        o.write(f'21\t{pos}\t{i}\t{r}\t{a}\t.\t.\t{info}\n')
