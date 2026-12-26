#!/usr/bin/env python3
"""SPDI test input for the database-mode matrix: random variants of each
SPDI form on the yeast genome, plus malformed and mismatching ones."""
import random
import sys

random.seed(7)
seqs, name = {}, None
for l in open(sys.argv[1]):
    if l.startswith(">"):
        name = l[1:].split()[0]
        seqs[name] = []
    else:
        seqs[name].append(l.strip())
seqs = {k: "".join(v).upper() for k, v in seqs.items()}
out = []
chrs = [c for c in seqs if c != "Mito"]
for i in range(60):
    c = random.choice(chrs)
    p = random.randint(1000, len(seqs[c]) - 1000)
    s = seqs[c]
    k = i % 6
    if k == 0:
        out.append(f"{c}:{p}:{s[p]}:{random.choice([b for b in 'ACGT' if b != s[p]])}")
    elif k == 1:
        out.append(f"{c}:{p}:{s[p:p+3]}:")
    elif k == 2:
        out.append(f"{c}:{p}:2:")
    elif k == 3:
        out.append(f"{c}:{p}::TTA")
    elif k == 4:
        out.append(f"{c}:{p}:1:{random.choice('ACGT')}")
    else:
        out.append(f"{c}:{p}:{s[p:p+2]}:GCA")
r = seqs["I"][2000]
out += [f"BK006935.2:2000:{r}:T", f"I:2000:{r}:{r}", "I:2000:GGGGG:T", "I:2000:2:A", "I:2000:0:0", "chrZ:100:A:T",
        "I:abc:A:T", "I:100:A", "I:100:A:T:G", "I:100:R:T", " I : 3000 : 1 : g ", "I:100::"]
print("\n".join(out))
