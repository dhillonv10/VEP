#!/usr/bin/env python3
"""Field-by-field comparison of two VEP VCF outputs (CSQ INFO field).

Records are matched on CHROM/POS/REF/ALT, CSQ entries on (Allele, Feature,
Feature_type). Order of entries and of '&'-joined consequence terms is
ignored. Prints a per-field mismatch table and example differences.

usage: compare.py truth.vcf test.vcf [--examples N] [--field NAME] [--ignore F1,F2]
"""
import argparse
import collections
import sys


def csq_format(path):
    with open(path) as f:
        for line in f:
            if line.startswith("##INFO=<ID=CSQ,"):
                fmt = line.split("Format: ", 1)[1].rsplit('"', 1)[0]
                return fmt.split("|")
            if line.startswith("#CHROM"):
                break
    sys.exit(f"no CSQ header in {path}")


def load(path):
    fields = csq_format(path)
    recs = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            key = (c[0], c[1], c[3], c[4])
            entries = {}
            for kv in c[7].split(";"):
                if kv.startswith("CSQ="):
                    for e in kv[4:].split(","):
                        vals = e.split("|")
                        d = dict(zip(fields, vals))
                        if "Consequence" in d:
                            d["Consequence"] = "&".join(sorted(d["Consequence"].split("&")))
                        entries[(d.get("Allele"), d.get("Feature"), d.get("Feature_type"))] = d
            recs[key] = entries
    return fields, recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("truth")
    ap.add_argument("test")
    ap.add_argument("--examples", type=int, default=3)
    ap.add_argument("--field", default=None, help="only show examples for this field")
    ap.add_argument("--ignore", default="", help="comma-separated fields to ignore")
    a = ap.parse_args()
    ignore = set(x for x in a.ignore.split(",") if x)
    tf, truth = load(a.truth)
    _, test = load(a.test)
    fields = [f for f in tf if f not in ignore]
    missing_recs = [k for k in truth if k not in test]
    extra_recs = [k for k in test if k not in truth]
    mism = collections.Counter()
    examples = collections.defaultdict(list)
    missing_e, extra_e, total, perfect = [], [], 0, 0
    for k, te in truth.items():
        oe = test.get(k)
        if oe is None:
            continue
        for ek, d in te.items():
            total += 1
            o = oe.get(ek)
            if o is None:
                missing_e.append((k, ek, d.get("Consequence")))
                continue
            ok = True
            for f in fields:
                if d.get(f, "") != o.get(f, ""):
                    ok = False
                    mism[f] += 1
                    if len(examples[f]) < a.examples:
                        examples[f].append((k, ek[1], d.get(f, ""), o.get(f, ""), d.get("Consequence")))
            perfect += ok
        for ek, d in oe.items():
            if ek not in te:
                extra_e.append((k, ek, d.get("Consequence")))
    print(f"records: truth={len(truth)} test={len(test)} missing={len(missing_recs)} extra={len(extra_recs)}")
    print(f"entries: truth={total} identical={perfect} ({100.0*perfect/max(total,1):.3f}%) missing={len(missing_e)} extra={len(extra_e)}")
    for f in fields:
        if mism[f]:
            print(f"  {f:20s} {mism[f]}")
    for f in fields:
        if a.field and f != a.field:
            continue
        for ex in examples[f]:
            print(f"[{f}] {ex[0]} {ex[1]} truth={ex[2]!r} test={ex[3]!r} csq={ex[4]}")
    for x in missing_e[: a.examples]:
        print("MISSING", x)
    for x in extra_e[: a.examples]:
        print("EXTRA", x)
    for x in missing_recs[: a.examples]:
        print("MISSING RECORD", x)
    return 0 if (perfect == total and not missing_e and not extra_e and not missing_recs) else 1


if __name__ == "__main__":
    sys.exit(main())
