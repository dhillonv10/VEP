"""Generate tandem-repeat and SV-type edge-case VCF records for parity tests.

Usage: python3 make_tr.py genome.fa annotation.gff3.gz out.vcf [seed]

Covers <CNV:TR> records with RUS/RUC, RUS/RB, RN with several repeat
sequences, missing values, CIRUC, multi-allelic SVLEN, <DUP:TANDEM> with
SVLEN, oversized repeats, and the symbolic-ALT spellings that
Parser::get_SO_term maps (mobile elements, CN=n, lowercase, unsupported).
"""
import gzip, random, sys

fa, gff, out = sys.argv[1:4]
random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 11)

seq = ''.join(l.strip().upper() for l in open(fa) if not l.startswith('>'))
exons = []
for line in gzip.open(gff, 'rt'):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    if len(f) > 8 and f[2] in ('exon', 'CDS'):
        exons.append((int(f[3]), int(f[4]), f[2]))
cds = [e for e in exons if e[2] == 'CDS' and e[1] - e[0] > 60]
recs = []


def add(pos, alt, info):
    recs.append((pos, alt, info))


def site():
    s, e, _ = random.choice(cds)
    return random.randint(s + 5, e - 40)


units = ['A', 'CA', 'GGC', 'AGAT', 'TTAGG']
for i in range(40):
    p = site()
    u = random.choice(units)
    k = random.randint(1, 9)
    svlen = len(u) * random.randint(1, 8)
    kind = i % 8
    if kind == 0:
        add(p, '<CNV:TR>', f'SVTYPE=CNV;SVLEN={svlen};RUS={u};RUC={k}')
    elif kind == 1:
        add(p, '<CNV:TR>', f'SVTYPE=CNV;SVLEN={svlen};RUS={u};RB={len(u) * k}')
    elif kind == 2:
        u2 = random.choice(units)
        add(p, '<CNV:TR>', f'SVTYPE=CNV;SVLEN={svlen};RN=2;RUS={u},{u2};RUC={k},{k + 1}')
    elif kind == 3:
        u2 = random.choice(units)
        add(p, '<CNV:TR>,<CNV:TR>', f'SVTYPE=CNV;SVLEN={svlen},{svlen + 3};RN=1,1;RUS={u},{u2};RUC={k},{k + 2}')
    elif kind == 4:
        add(p, '<CNV:TR>', f'SVTYPE=CNV;SVLEN={svlen};RUS=.;RUC={k};CIRUC=-1,1')
    elif kind == 5:
        add(p, '<CNV:TR>', f'SVTYPE=CNV;SVLEN={svlen};RUS={u};RB={len(u) * k + 1}')
    elif kind == 6:
        add(p, '<CNV:TR>', f'SVTYPE=CNV;SVLEN={svlen};RUS={u}')
    else:
        add(p, '<DUP:TANDEM>', f'SVTYPE=DUP;SVLEN={svlen}')
# oversized repeat (falls back to a structural variant)
p = site(); add(p, '<CNV:TR>', 'SVTYPE=CNV;SVLEN=30;RUS=CA;RUC=9000000')
# RN with a missing record
p = site(); add(p, '<CNV:TR>,<CNV:TR>', 'SVTYPE=CNV;SVLEN=12;RN=.,1;RUS=GT;RUC=3')
# symbolic ALT spellings
for alt, info in [
    ('<INS:ME:L1>', 'SVTYPE=INS;SVLEN=300'), ('<INS:ME:SVA>', 'SVTYPE=INS;SVLEN=300'),
    ('<DEL:ME:HERV>', 'SVTYPE=DEL;SVLEN=-200'), ('<DEL:ME>', 'SVTYPE=DEL;SVLEN=-150'),
    ('<INS:ME:XYZ>', 'SVTYPE=INS;SVLEN=100'), ('<CN=0>', 'SVTYPE=CNV;END=+400'),
    ('<CN=2>', 'SVTYPE=CNV;SVLEN=400'), ('<CN5>', 'SVTYPE=CNV;SVLEN=400'),
    ('<DUP:CN3>', 'SVTYPE=DUP;SVLEN=500'), ('<del>', 'SVTYPE=DEL;SVLEN=-300'),
    ('<CPX>', 'SVTYPE=CPX;SVLEN=300'), ('<INV>', 'SVTYPE=INV;SVLEN=700'),
    ('<FOO>', 'SVTYPE=BND'), ('<cnv>', 'SVLEN=900'),
]:
    p = site()
    if 'END=+' in info:
        info = info.replace('END=+400', f'END={p + 400}')
    add(p, alt, info)

recs.sort()
with open(out, 'w') as o:
    o.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for i, (p, alt, info) in enumerate(recs):
        o.write(f'21\t{p}\ttr{i + 1}\t{seq[p - 1]}\t{alt}\t.\t.\t{info}\n')
