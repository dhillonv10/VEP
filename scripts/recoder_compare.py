#!/usr/bin/env python3
"""variant_recoder parity: run Perl's variant_recoder and ours over
tests/recoder.txt and compare the JSON (object key order aside).

usage: recoder_compare.py VEP_ENV_BIN VARIANT_RECODER_RS [name-regex]
Perl outputs are cached in testdata/truth/recoder (delete to regenerate)."""
import json, os, re, shlex, subprocess, sys

E, RS = sys.argv[1], sys.argv[2]
pat = re.compile(sys.argv[3] if len(sys.argv) > 3 else ".")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "testdata")
os.makedirs(os.path.join(T, "truth/recoder"), exist_ok=True)
os.makedirs(os.path.join(T, "rs/recoder"), exist_ok=True)
VR = os.path.join(E, "..", "share", "ensembl-vep-115.2-1", "variant_recoder")
DB = "--host %s --port %s --user %s --species saccharomyces_cerevisiae" % (
    os.environ.get("VEP_TEST_DB_HOST", "127.0.0.1"), os.environ.get("VEP_TEST_DB_PORT", "3306"), os.environ.get("VEP_TEST_DB_USER", "ens"))

def run(cmd, out, err):
    env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0", PATH=E + ":" + os.environ["PATH"])
    with open(out, "w") as o, open(err, "w") as e:
        return subprocess.call(cmd, stdout=o, stderr=e, cwd=T, env=env)

PERL_AT = re.compile(r" at /\S+ line \d+(, <[^>]*> line \d+)?\.")

def norm(text):
    # a Perl error's " at FILE line N." (it names Perl's own files) is dropped
    try:
        return json.loads(PERL_AT.sub("", text))
    except ValueError:
        return None

def errors(path):
    lines = [l for l in open(path).read().splitlines() if not l.startswith("Use of uninitialized")]
    return [l for l in lines if l.strip() and ("ERROR" in l or "MSG" in l or "Unknown option" in l)]

bad = 0
for line in open(os.path.join(ROOT, "tests/recoder.txt")):
    if line.startswith("#") or not line.strip():
        continue
    name, args = [x.strip() for x in line.split("|", 1)]
    if not pat.search(name):
        continue
    args = shlex.split(args.replace("DB", DB))
    t_out, t_err = [os.path.join(T, "truth/recoder", name + x) for x in (".out", ".err")]
    r_out, r_err = [os.path.join(T, "rs/recoder", name + x) for x in (".out", ".err")]
    if not os.path.exists(t_out):
        rc = run([os.path.join(E, "perl"), VR] + args, t_out, t_err)
        open(t_out + ".rc", "w").write(str(rc))
    t_rc = int(open(t_out + ".rc").read())
    r_rc = run([RS] + args, r_out, r_err)
    t, r = open(t_out).read(), open(r_out).read()
    jt, jr = norm(t), norm(r)
    if name == "vr_help":
        ok = r.startswith("#----------------------#") and "--input_data" in r
        detail = ""
    elif jt is None and jr is None:
        ok = (t_rc != 0) == (r_rc != 0) and bool(errors(t_err)) == bool(errors(r_err))
        detail = "errors: %s | %s" % (errors(t_err)[:1], errors(r_err)[:1])
    else:
        ok = jt == jr and (not t.endswith("\n")) == (not r.endswith("\n"))
        detail = ""
        if not ok and jt is not None and jr is not None:
            ta, ra = jt if isinstance(jt, list) else [jt], jr if isinstance(jr, list) else [jr]
            for i in range(max(len(ta), len(ra))):
                a = ta[i] if i < len(ta) else None
                b = ra[i] if i < len(ra) else None
                if a != b:
                    detail = "item %d:\n   T: %s\n   R: %s" % (i, json.dumps(a, sort_keys=True)[:600], json.dumps(b, sort_keys=True)[:600])
                    break
    print("%-18s %s %s" % (name, "OK  " if ok else "DIFF", detail if not ok else ""))
    bad += not ok
print("%d failing" % bad)
sys.exit(1 if bad else 0)
