#!/usr/bin/env python3
"""Compare vep-rs matrix outputs (testdata/rs/matrix) with VEP truth
(testdata/truth/matrix).

Lines that legitimately differ (timestamps, command lines, software versions)
are dropped. Configurations where VEP's output order depends on Perl hash
ordering are compared order-insensitively within each variant. JSON is
compared semantically. Usage: matrix_compare.py [name-regex] [-v]
"""
import json
import os
import re
import sys
from collections import Counter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "testdata/truth/matrix")
R = os.path.join(ROOT, "testdata/rs/matrix")

# outputs whose per-variant line order is Perl-hash-order random
# (--ambiguous_hgvs: the protein changes one notation can mean)
UNORDERED = {"pick_allele", "per_gene", "pick_allele_gene", "individual", "individual_zyg", "process_ref_homs", "db_hgvs_amb"}

DROP = re.compile(
    r"^(## Output produced at|## Using API version|## VEP command-line|##VEP-command-line|##VEP=|"
    r"## ensembl|## vep-rs|## BioPerl|## HGNC|## sift|## polyphen|## gencode|## genebuild|## assembly|"
    r"## regbuild|## COSMIC|## ClinVar|## dbSNP|## 1000genomes|## gnomAD|## COSMIC|## Using cache in|## Connected to)"
)


# plugin values that join Perl hash keys: compared as sets of items
SET_SEPS = {"NearestExonJB": ",", "LoF_info": ",", "DeNovo": "&"}
SET_KEYS = tuple(SET_SEPS)
SET_RE = re.compile(r"\b(%s)=([^;\t]+)" % "|".join(SET_KEYS))


# UTRAnnotator's 5UTR_annotation: a list of hashes, both Perl hash ordered
UTR_RE = re.compile(r"\b(5UTR_annotation=)([^;\t|]+)")


# --database with local copies (base ydbl): Perl's DOMAINS order is whatever
# plan MySQL picks for each protein_feature query, which varies between
# queries for one translation in a single run; vep-rs uses a fixed order.
DOMAINS_RE = re.compile(r"\b(DOMAINS=)([^;\t]+)")
SORT_DOMAINS = False
# a protein domain: SOURCE:ID
DOMAIN_ITEM = re.compile(r"^[A-Za-z][\w\-().]*:[^&:]+$")


def set_norm(line):
    if SORT_DOMAINS:
        line = DOMAINS_RE.sub(lambda m: m.group(1) + ",".join(sorted(m.group(2).split(","))), line)
        # VCF CSQ: the &-joined DOMAINS field of each consequence
        if not line.startswith("#") and "CSQ=" in line:
            def dom(m):
                def entry(e):
                    fs = e.split("|")
                    fs = ["&".join(sorted(f.split("&"))) if "&" in f and all(DOMAIN_ITEM.match(x) for x in f.split("&")) else f for f in fs]
                    return "|".join(fs)
                return m.group(1) + ",".join(entry(e) for e in m.group(2).split(","))
            line = re.sub(r"(CSQ=)([^;\t]+)", dom, line)
    def f(m):
        sep = SET_SEPS[m.group(1)]
        return m.group(1) + "=" + sep.join(sorted(m.group(2).split(sep)))
    if "KozakContext=" in line and not line.startswith("#"):
        # in a VCF CSQ field the hashes are joined with &
        cols = line.split("\t")
        if len(cols) > 7:
            cols[7] = re.sub(r"(?<=\|)([^|,;]*KozakContext=[^|,;]*)(?=\|)", lambda m: "&".join(sorted(":".join(sorted(x.split(":"))) for x in m.group(1).split("&"))), cols[7])
            line = "\t".join(cols)
    line = UTR_RE.sub(lambda m: m.group(1) + ",".join(sorted(":".join(sorted(x.split(":"))) for x in m.group(2).split(","))), line)
    return SET_RE.sub(f, line)


def load(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        lines = [set_norm(l.rstrip("\n")) for l in f if not DROP.match(l)]
    # --tab: the 5UTR_annotation column
    head = next((i for i, l in enumerate(lines) if l.startswith("#Uploaded_variation\t")), None)
    if head is not None and "5UTR_annotation" in lines[head].split("\t"):
        k = lines[head].split("\t").index("5UTR_annotation")
        for i in range(head + 1, len(lines)):
            c = lines[i].split("\t")
            if len(c) > k and c[k] != "-":
                c[k] = ",".join(sorted(":".join(sorted(x.split(":"))) for x in c[k].split(",")))
                lines[i] = "\t".join(c)
    return lines


def json_set_norm(o):
    if isinstance(o, dict):
        out = {}
        for k, v in o.items():
            sk = [x for x in SET_KEYS if x.lower() == k.lower()]
            if sk and isinstance(v, str):
                sep = SET_SEPS[sk[0]]
                out[k] = sep.join(sorted(v.split(sep)))
            elif k.lower() == "zyg" and isinstance(v, list):
                out[k] = sorted(v)
            else:
                out[k] = json_set_norm(v)
        return out
    if isinstance(o, list):
        return [json_set_norm(x) for x in o]
    return o


def png_pixels(p):
    """A PNG's size and RGB pixels (the encodings differ by library)."""
    import struct, zlib
    b = open(p, "rb").read()
    i, idat, plte = 8, b"", None
    while i < len(b):
        n, kind = struct.unpack(">I4s", b[i:i + 8])
        data = b[i + 8:i + 8 + n]
        if kind == b"IHDR":
            w, h, depth, ctype = struct.unpack(">IIBB", data[:10])
        elif kind == b"PLTE":
            plte = [tuple(data[j:j + 3]) for j in range(0, len(data), 3)]
        elif kind == b"IDAT":
            idat += data
        i += 12 + n
    raw = zlib.decompress(idat)
    chans = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}[ctype]
    bpp = max(1, chans * depth // 8)
    stride = (w * chans * depth + 7) // 8
    rows, prev, pos = [], bytearray(stride), 0
    for _ in range(h):
        f, line = raw[pos], bytearray(raw[pos + 1:pos + 1 + stride])
        pos += 1 + stride
        for x in range(stride):
            a = line[x - bpp] if x >= bpp else 0
            c = prev[x - bpp] if x >= bpp else 0
            up = prev[x]
            if f == 1: line[x] = (line[x] + a) & 255
            elif f == 2: line[x] = (line[x] + up) & 255
            elif f == 3: line[x] = (line[x] + (a + up) // 2) & 255
            elif f == 4:
                pa, pb, pc = abs(up - c), abs(a - c), abs(a + up - 2 * c)
                pr = a if pa <= pb and pa <= pc else (up if pb <= pc else c)
                line[x] = (line[x] + pr) & 255
        prev = line
        if ctype == 3:
            per = 8 // depth
            idx = [(line[x // per] >> (8 - depth * (x % per + 1))) & ((1 << depth) - 1) for x in range(w)]
            rows.append(tuple(plte[k] for k in idx))
        else:
            rows.append(bytes(line))
    return (w, h, rows)


def rundir_diffs(name):
    """Files a plugin wrote to RUNDIR: the same names and contents (bgzipped
    files compared decompressed; indexes skipped). Subdirectories are
    walked; a file named by a process id (G2P's log) is compared as PID, and
    the run directory's own path inside a file as RUN/."""
    import gzip
    td, rd = os.path.join(T, name + ".d"), os.path.join(R, name + ".d")
    if not os.path.isdir(td):
        return None
    def listing(d):
        out = {}
        if not os.path.isdir(d):
            return out
        for base, dirs, files in os.walk(d):
            rel = os.path.relpath(base, d)
            if rel != ".":
                out[rel + "/"] = None
            for f in files:
                if f.endswith((".tbi", ".csi")):
                    continue
                key = os.path.normpath(os.path.join(rel, re.sub(r"^\d+(\.txt)$", r"PID\1", f)))
                out[key] = os.path.join(base, f)
        return out
    tl, rl = listing(td), listing(rd)
    bad = sorted(set(tl) ^ set(rl))
    def sqlite_dump(p):
        # SQLite files: the same tables and rows (the bytes differ by library),
        # streamed into a digest (LocalID's databases run to a gigabyte)
        import hashlib, sqlite3
        db = sqlite3.connect(p)
        h = hashlib.sha256()
        for (t,) in db.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name").fetchall():
            h.update(repr(("table", t)).encode())
            for row in db.execute('SELECT * FROM "%s" ORDER BY rowid' % t):
                h.update(repr(row).encode())
        for row in db.execute("SELECT type, name, tbl_name FROM sqlite_master WHERE type='index' ORDER BY name"):
            h.update(repr(row).encode())
        return ("sqlite", h.hexdigest())
    def content(p):
        head = open(p, "rb").read(16)
        if head == b"SQLite format 3\0":
            return sqlite_dump(p)
        if head[:8] == b"\x89PNG\r\n\x1a\n":
            return png_pixels(p)
        b = gzip.open(p).read() if p.endswith(".gz") else open(p, "rb").read()
        return re.sub(rb"\b(truth|rs)/matrix/", b"RUN/", b)
    for f in set(tl) & set(rl):
        if tl[f] is None:
            continue
        if content(tl[f]) != content(rl[f]):
            bad.append(f)
    return bad


def zyg_norm(line):
    # ZYG / IND lists are Perl-hash ordered
    return re.sub(r"(ZYG=)([^;\t]+)", lambda m: m.group(1) + ",".join(sorted(m.group(2).split(","))), line)


ZYG_FIELD = re.compile(r"^[^|&:]+:(HOM|HET|HOMREF)(&[^|&:]+:(HOM|HET|HOMREF))*$")


def csq_zyg_norm(entry):
    # the ZYG CSQ field (sample:zygosity&...) is Perl-hash ordered
    return "|".join("&".join(sorted(x.split("&"))) if ZYG_FIELD.match(x) else x for x in entry.split("|"))


def vcf_norm(line, unordered):
    if line.startswith("#"):
        return line
    f = line.split("\t")
    if len(f) > 7 and unordered:
        parts = f[7].split(";")
        out = []
        for p in parts:
            if "=" in p:
                k, v = p.split("=", 1)
                if k in ("CSQ", "ANN"):
                    v = ",".join(sorted(csq_zyg_norm(e) for e in v.split(",")))
                out.append(k + "=" + v)
            else:
                out.append(p)
        f[7] = ";".join(out)
    return "\t".join(f)


def group_key(line):
    return line.split("\t")[0]


def csq_zyg_only(line):
    if line.startswith("#"):
        return line
    f = line.split("\t")
    if len(f) > 7 and "ZYG" not in f[7]:
        f[7] = re.sub(r"\b(CSQ|ANN)=([^;\t]+)", lambda m: m.group(1) + "=" + ",".join(csq_zyg_norm(e) for e in m.group(2).split(",")), f[7])
    return "\t".join(f)


def compare_lines(name, t, r, unordered, verbose):
    if not unordered:
        # ZYG lists are Perl-hash ordered wherever they appear
        t = [csq_zyg_only(zyg_norm(x)) for x in t]
        r = [csq_zyg_only(zyg_norm(x)) for x in r]
    if unordered:
        t = [zyg_norm(x) for x in t]
        r = [zyg_norm(x) for x in r]
        if name.startswith("individual_zyg") or any(l.startswith("##fileformat") for l in t[:1]):
            t = [vcf_norm(x, True) for x in t]
            r = [vcf_norm(x, True) for x in r]
        # group consecutive lines per (variant, sample) and compare as multisets
        def groups(lines):
            out, cur, key = [], [], None
            for l in lines:
                k = group_key(l) if not l.startswith("#") else l
                if k != key and cur:
                    out.append(sorted(cur))
                    cur = []
                key = k
                cur.append(l)
            if cur:
                out.append(sorted(cur))
            return [x for g in out for x in g]
        t, r = groups(t), groups(r)
    n = max(len(t), len(r))
    diffs = [(i, t[i] if i < len(t) else None, r[i] if i < len(r) else None) for i in range(n) if (t[i] if i < len(t) else None) != (r[i] if i < len(r) else None)]
    return len(t), diffs


def json_canon(o):
    return json.dumps(o, sort_keys=True)


def compare_json(t, r):
    diffs = []
    n = max(len(t), len(r))
    for i in range(n):
        a = json_set_norm(json.loads(t[i])) if i < len(t) else None
        b = json_set_norm(json.loads(r[i])) if i < len(r) else None
        if a != b:
            diffs.append((i, json_canon(a), json_canon(b)))
    return len(t), diffs


def warnings(path):
    if not os.path.exists(path):
        return Counter()
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f if "Parent entries" not in l]
    # VEP's HGVS/SPDI parsers try the core then the otherfeatures adaptors
    # (the core again when there is none) and print each distinct error,
    # joined by a newline: the same exception twice when the clock ticked
    # between the tries
    lines = [l for l in lines if not l.startswith("Date (localtime)")]
    out, i = [], 0
    while i < len(lines):
        out.append(lines[i])
        if lines[i].startswith("WARNING: "):
            j = i + 1
            while j < len(lines) and not lines[j].startswith("WARNING: "):
                j += 1
            body = lines[i + 1:j]
            n = len(body)
            if n > 1 and n % 2 == 1 and body[n // 2] == "" and body[:n // 2] == body[n // 2 + 1:]:
                body = body[:n // 2]
            out.extend(body)
            i = j
            continue
        i += 1
    # Perl's @INC list in plugin load failures is install-specific
    c = Counter(re.sub(r" \(@INC contains: .*", "", l) for l in out)
    # Perl appends the source location to a die message without a newline
    perl_loc = re.compile(r" at \S+\.p[lm] line \d+(, <\S+> line \d+)?\.$")
    c = Counter({perl_loc.sub("", k): v for k, v in c.items()})
    # lists of Perl hash keys in messages
    c = Counter({re.sub(r"(individual IDs in PED file: )(\S+)", lambda m: m.group(1) + ",".join(sorted(m.group(2).split(","))), k): v for k, v in c.items()})
    # per-run directories (RUNDIR) differ between the two sides
    c = Counter({re.sub(r"\b(truth|rs)/matrix/", "RUN/", k): v for k, v in c.items()})
    # Bio::EnsEMBL exception blocks: stack traces and dates are
    # install-specific, and VEP repeats a block once per distinct date
    for k in list(c):
        if re.match(r"^(STACK |Date \(localtime\)|Ensembl API version|-{20,}$)", k):
            del c[k]
        elif re.match(r"^(WARNING: Plugin '.*' went wrong|-+ EXCEPTION -+$|MSG: )", k):
            c[k] = 1
    return c


# text stats sections whose order VEP sorts with ties broken by Perl hash order
TIE_SECTIONS = ("[Variants by chromosome]", "[SIFT summary]", "[PolyPhen summary]")


def stats_norm(lines):
    out = []
    sec, buf = None, []
    lines = list(lines) + ["[end]"]
    fixed = []
    for l in lines:
        if l.startswith("[") and l.endswith("]"):
            fixed.extend(sorted(buf) if sec in TIE_SECTIONS else buf)
            buf, sec = [], l
            fixed.append(l)
        else:
            buf.append(l)
    lines = fixed[:-1]
    for l in lines:
        if re.match(r"^(Start time|End time|Run time|Command line options|VEP version|vep-rs version|Input file|Output file)\t", l):
            continue
        # the database host (a local copy says "local")
        l = re.sub(r"^(Annotation sources\t\S+) on \S+$", r"\1", l)
        l = re.sub(r"<tr><td>(Start time|End time|Run time|Command line options|VEP version \(API\)|vep-rs version|Input file|Output file)</td><td>.*?</td></tr>", "", l)
        out.append(l)
    return out


def known_diffs():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests", "known_diffs.txt")
    out = {}
    if os.path.exists(path):
        for l in open(path):
            l = l.split("#", 1)[0].split()
            if len(l) == 2:
                out.setdefault(l[0], set()).add(l[1])
    return out


def variant_id(line):
    if line is None:
        return None
    f = line.split("\t")
    # VCF: ID is column 3; tab/default: Uploaded_variation is column 1
    return f[2] if len(f) > 7 and re.match(r"^\S+\t\d+\t", line) else f[0]


def matrix_args():
    """name -> argument string from tests/matrix.txt"""
    out = {}
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests", "matrix.txt")
    for line in open(path):
        if line.startswith("#") or "|" not in line:
            continue
        parts = [x.strip() for x in line.split("|")]
        out[parts[0]] = parts[2] if len(parts) > 2 else ""
    return out


def matrix_bases():
    """name -> base from tests/matrix.txt"""
    out = {}
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tests", "matrix.txt")
    for line in open(path):
        if line.startswith("#") or "|" not in line:
            continue
        parts = [x.strip() for x in line.split("|")]
        out[parts[0]] = parts[3] if len(parts) > 3 else "gff21"
    return out


def main():
    pat = re.compile(sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else ".")
    verbose = "-v" in sys.argv
    names = sorted({f[:-4] for f in os.listdir(T) if f.endswith((".out", ".log"))})
    total_bad = 0
    for name in names:
        if not pat.search(name):
            continue
        if not os.path.exists(os.path.join(T, name + ".out")):
            # VEP stopped before writing output: the same error, and no output
            def msgs(p):
                if not os.path.exists(p):
                    return None
                return [l.rstrip("\n") for l in open(p, errors="replace") if l.startswith("MSG: ")]
            mt, mr = msgs(os.path.join(T, name + ".log")), msgs(os.path.join(R, name + ".log"))
            ok = mr is not None and mt == mr and not os.path.exists(os.path.join(R, name + ".out"))
            print(f"{name:20s} {'OK' if ok else 'DIFF'}   error-only: {mt[0][:60] if mt else '-'}")
            if not ok:
                total_bad += 1
                if verbose:
                    print("     T:", mt, "\n     R:", mr)
            continue
        global SORT_DOMAINS
        SORT_DOMAINS = matrix_bases().get(name) == "ydbl"
        t = load(os.path.join(T, name + ".out"))
        r = load(os.path.join(R, name + ".out"))
        if r is None:
            print(f"{name:20s} MISSING")
            total_bad += 1
            continue
        if name.startswith("json") or "--json" in matrix_args().get(name, ""):
            n, d = compare_json(t, r)
        else:
            n, d = compare_lines(name, t, r, name in UNORDERED, verbose)
        known = known_diffs().get(name, set())
        nk = len(d)
        d = [x for x in d if not (variant_id(x[1]) in known and variant_id(x[2]) in known)]
        nk -= len(d)
        wt = warnings(os.path.join(T, name + ".out_warnings.txt"))
        wr = warnings(os.path.join(R, name + ".out_warnings.txt"))
        wd = (wt - wr) + (wr - wt)
        extra = ""
        for ext in ("stats.txt", "stats.html"):
            tp, rp = os.path.join(T, f"{name}.{ext}"), os.path.join(R, f"{name}.{ext}")
            if os.path.exists(tp):
                st, sr = stats_norm(load(tp)), stats_norm(load(rp) or [])
                sd = sum(1 for i in range(max(len(st), len(sr))) if (st[i] if i < len(st) else None) != (sr[i] if i < len(sr) else None))
                extra += f" {ext}:{'OK' if sd == 0 else str(sd) + ' diff'}"
                if sd and verbose:
                    for i in range(max(len(st), len(sr))):
                        a = st[i] if i < len(st) else None
                        b = sr[i] if i < len(sr) else None
                        if a != b:
                            print(f"   stats {i}\n     T: {str(a)[:3000]}\n     R: {str(b)[:3000]}")
                            break
        files_bad = rundir_diffs(name)
        if files_bad is not None:
            extra += " files:" + ("OK" if not files_bad else "DIFF(" + ",".join(files_bad) + ")")
        status = "OK" if not d and not wd and not files_bad else "DIFF"
        if d or wd or files_bad:
            total_bad += 1
        known_s = f" known={nk}" if nk else ""
        print(f"{name:20s} {status:4s} lines={n} diffs={len(d)}{known_s} warn_diffs={sum(wd.values())}{extra}")
        if verbose:
            for i, a, b in d[:8]:
                print(f"   @{i}\n     T: {a}\n     R: {b}")
            for w, c in list(wd.items())[:8]:
                print(f"   W {'T' if wt[w] > wr[w] else 'R'}: {w}")
    sys.exit(1 if total_bad else 0)


if __name__ == "__main__":
    main()
