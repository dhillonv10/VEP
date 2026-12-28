#!/usr/bin/env python3
"""haplo (Haplosaurus) parity: run Perl's haplo and ours over
tests/haplo.txt and compare their output (text exactly, JSON parsed).

usage: haplo_compare.py VEP_ENV_BIN HAPLO_RS [name-regex]

Inputs are written to testdata/haplo/ on first use. Perl reads a copy in
which a missing allele of a called genotype is "0": Perl took a missing
allele for an empty one and deleted the reference bases, where we leave
the reference alone (src/haplo.rs), so the two agree on that copy while
we read the original. Perl outputs are cached in testdata/truth/haplo
(delete to regenerate).

JSON: a CDS diff's variation_feature link that we give and Perl does not
is dropped before comparing (Perl matched diffs with the CDS coordinates
the buffer's last transcript left on a shared variant) and counted."""
import gzip, hashlib, json, os, re, shlex, subprocess, sys

E, RS = sys.argv[1], sys.argv[2]
pat = re.compile(sys.argv[3] if len(sys.argv) > 3 else ".")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "testdata")
HD = os.path.join(T, "haplo")
for d in (HD, os.path.join(T, "truth/haplo"), os.path.join(T, "rs/haplo")):
    os.makedirs(d, exist_ok=True)
HAPLO = os.path.join(E, "..", "share", "ensembl-vep-115.2-1", "haplo")


def read_lines(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        return f.read().splitlines()


def sanitize_gt(gt):
    """A called genotype with missing alleles: those become 0; a haploid
    call gains a reference allele."""
    if gt in ("", "."):
        return gt
    sep = "|" if "|" in gt else "/"
    parts = gt.split(sep)
    if all(p == "." for p in parts):
        return gt
    parts = ["0" if p == "." else p for p in parts]
    if len(parts) == 1:
        parts.append("0")
    return sep.join(parts)


def sanitize(lines):
    out = []
    for l in lines:
        if l.startswith("#"):
            out.append(l)
            continue
        f = l.split("\t")
        fmt = f[8].split(":") if len(f) > 8 else []
        if "GT" in fmt:
            gi = fmt.index("GT")
            n_alt = len(f[4].split(","))
            for k in range(9, len(f)):
                sub = f[k].split(":")
                if gi < len(sub):
                    # an allele index past ALT reads as missing too
                    g = sub[gi]
                    sep = "|" if "|" in g else "/"
                    g = sep.join("." if (p.isdigit() and int(p) > n_alt) else p for p in g.split(sep))
                    sub[gi] = sanitize_gt(g)
                f[k] = ":".join(sub)
        out.append("\t".join(f))
    return out


def make_inputs():
    srcs = {
        "yeast_small": read_lines(os.path.join(T, "yeast/ld/sgrp_I.vcf.gz"))[:150],
        "yeast_I": read_lines(os.path.join(T, "yeast/ld/sgrp_I.vcf.gz")),
        "yeast_II": read_lines(os.path.join(T, "yeast/ld/sgrp_II.vcf.gz")),
        "nohit": [
            "##fileformat=VCFv4.2",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB",
            "chrZ\t100\tz1\tA\tG\t.\t.\t.\tGT\t0|1\t1|1",
            "I\t1\tn1\tC\tA\t.\t.\t.\tGT\t0|1\t0|0",
        ],
    }
    # Perl's haplo needs hours for all 3,000 chr21 records: every sixth
    # (h21), and every thirtieth for the JSON and filtered runs (h21s)
    m21 = read_lines(os.path.join(T, "mixed21.vcf"))
    head = [l for l in m21 if l.startswith("#")]
    body = [l for l in m21 if not l.startswith("#")]
    srcs["h21"] = head + body[::6]
    srcs["h21s"] = head + body[::30]
    for name, lines in srcs.items():
        p = os.path.join(HD, name + ".vcf")
        if not os.path.exists(p):
            open(p, "w").write("\n".join(lines) + "\n")
            open(os.path.join(HD, name + ".perl.vcf"), "w").write("\n".join(sanitize(lines)) + "\n")


def make_freqs():
    """Frequency files over the protein haplotypes of yeast_small."""
    if os.path.exists(os.path.join(HD, "freqs.txt")):
        return
    out = os.path.join(HD, "freqs_src.json")
    subprocess.check_call([RS, "-i", os.path.join(HD, "yeast_small.vcf"), "--cache", "--offline", "--dir_cache", "yeast",
                           "--species", "saccharomyces_cerevisiae", "--json", "-o", out, "--force", "--quiet"], cwd=T)
    rows = []
    for l in open(out):
        d = json.loads(l)
        for i, p in enumerate(d["protein_haplotypes"]):
            rows.append((p["hex"], d["transcript_id"], i))
    with open(os.path.join(HD, "freqs.txt"), "w") as f:
        f.write("#hex\tAFR\tEUR\tnote\n")
        for k, (h, t, i) in enumerate(rows):
            f.write("%s\t%.3f\t%.3f\tn%d\n" % (h, (k % 10) / 10.0, (k % 7) / 7.0, k))
    with open(os.path.join(HD, "freqs_tr.txt"), "w") as f:
        f.write("# hex transcript freq\n")
        for k, (h, t, i) in enumerate(rows):
            f.write("%s\t%s\t%.2f\n" % (h, t, (k % 5) / 5.0))
            f.write("%s\tOTHER_%s\t0.5\n" % (h, t))
    with open(os.path.join(HD, "freqs_nohead.txt"), "w") as f:
        for k, (h, t, i) in enumerate(rows):
            f.write("%s\t%.4f\tlabel%d\n" % (h, (k % 9) / 9.0, k))


def run(cmd, out, err):
    env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0", PATH=E + ":" + os.environ["PATH"])
    with open(err, "w") as e:
        return subprocess.call(cmd, stdout=e, stderr=subprocess.STDOUT, cwd=T, env=env)


def strip_links(t, r):
    """Drop our CDS diff links that Perl lacks; return how many."""
    n = 0
    for th, rh in zip(t.get("cds_haplotypes", []), r.get("cds_haplotypes", [])):
        for td, rd in zip(th.get("diffs", []), rh.get("diffs", [])):
            if "variation_feature" in rd and "variation_feature" not in td:
                rd.pop("variation_feature")
                rd.pop("variation_feature_id", None)
                n += 1
    return n


def first_diff(a, b, path=""):
    if type(a) != type(b):
        return "%s: %r | %r" % (path, str(a)[:150], str(b)[:150])
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if a.get(k) != b.get(k):
                if k not in a or k not in b:
                    return "%s.%s: %r | %r" % (path, k, str(a.get(k))[:150], str(b.get(k))[:150])
                return first_diff(a[k], b[k], path + "." + k)
    if isinstance(a, list):
        if len(a) != len(b):
            return "%s: len %d | %d" % (path, len(a), len(b))
        for i, (x, y) in enumerate(zip(a, b)):
            if x != y:
                return first_diff(x, y, "%s[%d]" % (path, i))
    return "%s: %r | %r" % (path, str(a)[:150], str(b)[:150])


make_inputs()
bad = 0
for line in open(os.path.join(ROOT, "tests/haplo.txt")):
    if line.startswith("#") or not line.strip():
        continue
    name, inp, args = [x.strip() for x in line.split("|", 2)]
    if not pat.search(name):
        continue
    if "freqs" in args:
        make_freqs()
    args = shlex.split(args)
    t_out = os.path.join(T, "truth/haplo", name + ".out")
    r_out = os.path.join(T, "rs/haplo", name + ".out")
    if not os.path.exists(t_out + ".rc"):
        rc = run([os.path.join(E, "perl"), HAPLO, "-i", os.path.join(HD, inp + ".perl.vcf"), "-o", t_out, "--force"] + args, t_out, t_out + ".err")
        open(t_out + ".rc", "w").write(str(rc))
    if os.path.exists(r_out):
        os.remove(r_out)
    r_rc = run([RS, "-i", os.path.join(HD, inp + ".vcf"), "-o", r_out, "--force"] + args, r_out, r_out + ".err")
    t = open(t_out).read() if os.path.exists(t_out) else None
    r = open(r_out).read() if os.path.exists(r_out) else None
    detail, links = "", 0
    if t is None or r is None:
        ok = t is None and r is None
        detail = "output: perl %s, ours %s" % ("yes" if t is not None else "none", "yes" if r is not None else "none")
    elif "--json" in args:
        tl, rl = t.splitlines(), r.splitlines()
        ok = len(tl) == len(rl)
        detail = "" if ok else "records %d | %d" % (len(tl), len(rl))
        for i, (a, b) in enumerate(zip(tl, rl)):
            ja, jb = json.loads(a), json.loads(b)
            links += strip_links(ja, jb)
            if ja != jb:
                ok = False
                detail = "record %d (%s): %s" % (i, ja.get("transcript_id"), first_diff(ja, jb))
                break
    else:
        tl, rl = t.splitlines(), r.splitlines()
        ok = tl == rl
        if not ok:
            for i in range(max(len(tl), len(rl))):
                a = tl[i] if i < len(tl) else None
                b = rl[i] if i < len(rl) else None
                if a != b:
                    detail = "line %d of %d|%d:\n   T: %s\n   R: %s" % (i + 1, len(tl), len(rl), str(a)[:300], str(b)[:300])
                    break
    n = len((r or "").splitlines())
    extra = " (+%d links Perl lost)" % links if links else ""
    print("%-18s %s lines=%d%s %s" % (name, "OK  " if ok else "DIFF", n, extra, "" if ok else detail))
    bad += not ok
print("%d failing" % bad)
sys.exit(1 if bad else 0)
