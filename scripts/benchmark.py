#!/usr/bin/env python3
"""Times vep-rs against Ensembl VEP 115 on the test data and checks that
the two outputs agree.

usage: benchmark.py VEP_ENV_BIN VEP_RS_BIN [--only ID,ID] [--skip-perl]
(filter_vep, variant_recoder and haplo are taken from VEP_RS_BIN's directory)
                    [--out benchmarks.json]

Each scenario runs once per tool in testdata/, wall time and peak memory
(max RSS of the process tree's largest member) recorded. Agreement is the
share of output data lines (headers aside) found in both outputs, as a
multiset: 100% means the same lines, in any order.
"""
import argparse
import collections
import json
import os
import platform
import shlex
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = os.path.join(ROOT, "testdata")
DB = "--host 127.0.0.1 --port 3306 --user ens"

SCENARIOS = [
    # id, description, input, arguments, Perl-only arguments, rs-only arguments
    ("gff_clinvar", "GFF3 + FASTA, 52,000 ClinVar chr21 variants",
     "clinvar21.vcf", "--gff chr21.sorted.gff3.gz --fasta chr21.fa --vcf", "", "--gff_vep_compat"),
    ("cache_clinvar", "chr21 cache + FASTA, 52,000 variants, --everything",
     "clinvar21.vcf", "--cache --offline --dir_cache hcache --fasta chr21.fa --everything --vcf", "", ""),
    ("cache_clinvar_fork4", "as above, --fork 4",
     "clinvar21.vcf", "--cache --offline --dir_cache hcache --fasta chr21.fa --everything --vcf --fork 4", "", ""),
    ("cache_small", "chr21 cache + FASTA, 3,000 variants, --everything (start-up bound)",
     "mixed21.vcf", "--cache --offline --dir_cache hcache --fasta chr21.fa --everything --vcf", "", ""),
    ("cache_synthetic_tab", "chr21 cache, 26,400 synthetic variants, tab output, --hgvs --check_existing",
     "synthetic21.vcf", "--cache --offline --dir_cache hcache --fasta chr21.fa --hgvs --check_existing --tab", "", ""),
    ("db_yeast", "--database (local MySQL, yeast), 444 variants, --check_existing --hgvs",
     "yeast/ld_input.vcf", f"--database {DB} --species saccharomyces_cerevisiae --check_existing --hgvs --vcf", "", ""),
]

# The other programs of the VEP package: id, description, program,
# arguments (input included), output given as -o (or captured from stdout)
TOOLS = [
    ("filter_vep", "filter_vep on the 52,000-variant --everything VCF",
     "filter_vep", "-i bench/cache_clinvar.rs.out --filter \"IMPACT is HIGH or (SIFT match deleterious and gnomADe_AF < 0.01)\" --force_overwrite", "-o"),
    ("variant_recoder", "variant_recoder, 1,000 yeast VCF records, all fields (local MySQL)",
     "variant_recoder", f"-i yeast/db1k.vcf --vcf_string {DB} --species saccharomyces_cerevisiae", None),
    ("haplo_yeast", "haplo, SGRP chr I (982 records, 39 strains), cache + FASTA",
     "haplo", "-i haplo/yeast_I.perl.vcf --cache --offline --dir_cache yeast --species saccharomyces_cerevisiae --fasta yeast/genome.fa --force", "-o"),
    ("haplo_h21", "haplo, 100 chr21 records (every 30th of mixed21), 2 samples, cache + FASTA",
     "haplo", "-i haplo/h21s.perl.vcf --cache --offline --dir_cache hcache --fasta chr21.fa --force", "-o"),
]


# Linux keeps a process's peak-RSS mark across exec, so a command started
# from this (large, by then) process would inherit its peak: each command
# is started from a small helper process instead.
HELPER = r"""
import os, sys
p = os.fork()
if p == 0:
    os.execv("/bin/sh", ["sh", "-c", sys.argv[1]])
_, status, ru = os.wait4(p, 0)
print(ru.ru_maxrss, os.waitstatus_to_exitcode(status))
"""


def run(cmd, out_path):
    """(seconds, peak RSS in MiB, exit code) of a command."""
    if os.path.exists(out_path):
        os.remove(out_path)
    t0 = time.perf_counter()
    p = subprocess.run([sys.executable, "-c", HELPER, cmd], cwd=T, stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, text=True)
    secs = time.perf_counter() - t0
    # the largest peak among the shell and its waited-for descendants
    rss, rc = p.stdout.split()[-2:]
    return secs, int(rss) / 1024.0, int(rc)


def data_lines(path):
    c = collections.Counter()
    if not os.path.exists(path):
        return c
    with open(path, errors="replace") as f:
        for line in f:
            if not line.startswith("##"):
                c[line] += 1
    return c


def agreement(a, b):
    ca, cb = data_lines(a), data_lines(b)
    total = max(sum(ca.values()), sum(cb.values()))
    if total == 0:
        return None
    return 100.0 * sum((ca & cb).values()) / total


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vep_env_bin")
    ap.add_argument("vep_rs")
    ap.add_argument("--only")
    ap.add_argument("--skip-perl", action="store_true")
    ap.add_argument("--out", default=os.path.join(T, "bench", "benchmarks.json"))
    a = ap.parse_args()
    os.makedirs(os.path.join(T, "bench"), exist_ok=True)
    prev = {}
    if os.path.exists(a.out):
        prev = {r["id"]: r for r in json.load(open(a.out)).get("results", [])}
    only = set(a.only.split(",")) if a.only else None
    E = a.vep_env_bin
    results = []
    for sid, desc, inp, args, perl_args, rs_args in SCENARIOS:
        if only and sid not in only:
            if sid in prev:
                results.append(prev[sid])
            continue
        r = {"id": sid, "description": desc}
        po, ro = f"bench/{sid}.vep.out", f"bench/{sid}.rs.out"
        if a.skip_perl and sid in prev:
            r.update({k: prev[sid][k] for k in ("vep_s", "vep_mib", "vep_rc") if k in prev[sid]})
        else:
            cmd = (f"PERL_HASH_SEED=0 PATH={E}:$PATH {E}/perl {E}/vep -i {inp} {args} {perl_args} "
                   f"--no_stats --force_overwrite -o {po}")
            r["vep_s"], r["vep_mib"], r["vep_rc"] = run(cmd, os.path.join(T, po))
        cmd = f"VEP_RS_NO_UPDATE_CHECK=1 {shlex.quote(a.vep_rs)} -i {inp} {args} {rs_args} --no_stats --force_overwrite -o {ro}"
        r["rs_s"], r["rs_mib"], r["rs_rc"] = run(cmd, os.path.join(T, ro))
        r["agreement_pct"] = agreement(os.path.join(T, po), os.path.join(T, ro))
        print(json.dumps(r), flush=True)
        results.append(r)
    share = os.path.join(E, "..", "share", "ensembl-vep-115.2-1")
    rs_dir = os.path.dirname(os.path.abspath(a.vep_rs))
    for sid, desc, prog, args, out_opt in TOOLS:
        if only and sid not in only:
            if sid in prev:
                results.append(prev[sid])
            continue
        r = {"id": sid, "description": desc}
        po, ro = f"bench/{sid}.vep.out", f"bench/{sid}.rs.out"
        def tail(o):
            return f"{out_opt} {o}" if out_opt else f"> {o}"
        if a.skip_perl and sid in prev:
            r.update({k: prev[sid][k] for k in ("vep_s", "vep_mib", "vep_rc") if k in prev[sid]})
        else:
            cmd = f"PERL_HASH_SEED=0 PATH={E}:$PATH {E}/perl {share}/{prog} {args} {tail(po)}"
            r["vep_s"], r["vep_mib"], r["vep_rc"] = run(cmd, os.path.join(T, po))
        cmd = f"VEP_RS_NO_UPDATE_CHECK=1 {shlex.quote(os.path.join(rs_dir, prog))} {args} {tail(ro)}"
        r["rs_s"], r["rs_mib"], r["rs_rc"] = run(cmd, os.path.join(T, ro))
        r["agreement_pct"] = agreement(os.path.join(T, po), os.path.join(T, ro))
        print(json.dumps(r), flush=True)
        results.append(r)
    info = {
        "machine": f"{platform.machine()}, {os.cpu_count()} CPUs, {platform.system()} {platform.release()}",
        "date": time.strftime("%Y-%m-%d"),
        "results": results,
    }
    json.dump(info, open(a.out, "w"), indent=1)
    print()
    print("| scenario | VEP 115 | vep-rs | speed-up | VEP peak RSS | vep-rs peak RSS | identical lines |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    for r in results:
        if "vep_s" not in r:
            continue
        sp = r["vep_s"] / r["rs_s"] if r["rs_s"] else float("nan")
        ag = "-" if r.get("agreement_pct") is None else f"{r['agreement_pct']:.3f}%"
        print(f"| {r['description']} | {fmt_t(r['vep_s'])} | {fmt_t(r['rs_s'])} | {sp:.0f}x | "
              f"{r['vep_mib']:.0f} MiB | {r['rs_mib']:.0f} MiB | {ag} |")


def fmt_t(s):
    if s >= 60:
        return f"{int(s // 60)} m {int(s % 60):02d} s"
    return f"{s:.1f} s"


if __name__ == "__main__":
    sys.exit(main())
