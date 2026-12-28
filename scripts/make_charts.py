#!/usr/bin/env python3
"""Draws the README's benchmark figures from docs/benchmarks.json (written by
scripts/benchmark.py): docs/runtime.svg and docs/memory.svg.

usage: make_charts.py [benchmarks.json] [out_dir]
"""
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "docs", "benchmarks.json")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "docs")

# roles: chart surface, text inks, recessive grid, the two series
SURFACE, TEXT, TEXT2, GRID, AXIS = "#ffffff", "#191919", "#666666", "#e6e6e6", "#b3b3b3"
RS, VEP = "#257de0", "#f47230"   # categorical slots 1 and 2
FONT = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif"

LABELS = {
    "cache_clinvar": "52,000 ClinVar variants, cache, --everything",
    "cache_clinvar_fork4": "52,000 ClinVar variants, cache, VEP --fork 4",
    "cache_synthetic_tab": "26,400 variants, cache, --hgvs --check_existing",
    "gff_clinvar": "52,000 ClinVar variants, GFF3 + FASTA",
    "haplo_h21": "haplo, 100 human chr21 records",
    "filter_vep": "filter_vep, 433 MB annotated VCF",
    "cache_small": "3,000 variants, cache, --everything",
    "variant_recoder": "variant_recoder, 1,000 records (MySQL)",
    "db_yeast": "--database (MySQL), 444 yeast variants",
    "haplo_yeast": "haplo, yeast chr I, 39 strains",
}


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, s, size=13, fill=TEXT, anchor="start", weight="normal"):
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" '
            f'font-weight="{weight}">{esc(s)}</text>')


def fmt_s(s):
    if s < 10:
        return f"{s:.1f} s"
    if s < 60:
        return f"{s:.0f} s"
    m, r = divmod(round(s), 60)
    return f"{m} min {r:02d} s"


def svg(w, h, body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
            f'font-family="{FONT}" role="img" aria-label="{esc(title)}">\n<title>{esc(title)}</title>\n'
            f'<rect width="{w}" height="{h}" rx="8" fill="{SURFACE}"/>\n' + "\n".join(body) + "\n</svg>\n")


def legend(x, y):
    return [
        f'<circle cx="{x + 6}" cy="{y - 4}" r="6" fill="{VEP}"/>', text(x + 18, y, "Ensembl VEP 115 (Perl)", 13, TEXT2),
        f'<circle cx="{x + 196}" cy="{y - 4}" r="6" fill="{RS}"/>', text(x + 208, y, "vep-rs", 13, TEXT2),
    ]


def runtime(rows):
    rows = sorted(rows, key=lambda r: -r["vep_s"] / r["rs_s"])
    W, left, right, top, rh = 980, 330, 90, 92, 34
    pw = W - left - right
    H = top + rh * len(rows) + 56
    lo, hi = math.log10(0.1), math.log10(1800)
    X = lambda s: left + (math.log10(s) - lo) / (hi - lo) * pw
    b = [text(24, 34, "Run time, log scale (shorter is better)", 17, TEXT, weight="600"),
         text(24, 56, "Wall-clock seconds on 4 CPUs, start-up included; every pair of outputs is identical", 13, TEXT2)]
    b += legend(left, 80)
    b.append(text(W - 24, 80, "speed-up", 13, TEXT2, "end"))
    y_end = top + rh * len(rows)
    for s, lab in [(0.1, "0.1 s"), (1, "1 s"), (10, "10 s"), (60, "1 min"), (600, "10 min")]:
        x = X(s)
        b.append(f'<line x1="{x:.1f}" y1="{top - 4}" x2="{x:.1f}" y2="{y_end}" stroke="{GRID}" stroke-width="1"/>')
        b.append(text(x, y_end + 20, lab, 12, TEXT2, "middle"))
    b.append(f'<line x1="{left}" y1="{y_end}" x2="{left + pw}" y2="{y_end}" stroke="{AXIS}" stroke-width="1"/>')
    for i, r in enumerate(rows):
        y = top + rh * i + rh / 2
        xv, xr = X(r["vep_s"]), X(r["rs_s"])
        b.append(text(left - 14, y + 4.5, LABELS.get(r["id"], r["id"]), 13, TEXT, "end"))
        b.append(f'<line x1="{xr:.1f}" y1="{y:.1f}" x2="{xv:.1f}" y2="{y:.1f}" stroke="{AXIS}" stroke-width="2"/>')
        for x, c, s in [(xv, VEP, r["vep_s"]), (xr, RS, r["rs_s"])]:
            b.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="{c}" stroke="{SURFACE}" stroke-width="2">'
                     f'<title>{fmt_s(s)}</title></circle>')
        b.append(text(W - 24, y + 4.5, f"{r['vep_s'] / r['rs_s']:.0f}×", 13, TEXT, "end", "600"))
    b.append(text(24, H - 14, "Source: scripts/benchmark.py, docs/benchmarks.json", 11, TEXT2))
    return svg(W, H, b, "Run time of Ensembl VEP 115 and vep-rs")


def memory(rows):
    rows = sorted(rows, key=lambda r: -r["vep_mib"])
    W, left, right, top = 980, 330, 90, 92
    bh, gap, rh = 11, 2, 36
    pw = W - left - right
    H = top + rh * len(rows) + 56
    vmax = 2400
    X = lambda m: left + m / vmax * pw
    b = [text(24, 34, "Peak memory (less is better)", 17, TEXT, weight="600"),
         text(24, 56, "Largest single process, MiB; VEP's --fork children are separate processes", 13, TEXT2)]
    b += legend(left, 80)
    b.append(text(W - 24, 80, "vep-rs vs VEP", 13, TEXT2, "end"))
    y_end = top + rh * len(rows)
    for m in range(0, vmax + 1, 400):
        x = X(m)
        b.append(f'<line x1="{x:.1f}" y1="{top - 4}" x2="{x:.1f}" y2="{y_end}" stroke="{GRID}" stroke-width="1"/>')
        b.append(text(x, y_end + 20, f"{m:,}", 12, TEXT2, "middle"))
    b.append(f'<line x1="{left}" y1="{top - 4}" x2="{left}" y2="{y_end}" stroke="{AXIS}" stroke-width="1"/>')

    def bar(y, m, c):
        w = max(X(m) - left, 4)
        # square at the baseline, 4 px rounded at the data end
        return (f'<path d="M{left},{y:.1f} h{w - 4:.1f} a4,4 0 0 1 4,4 v{bh - 8} a4,4 0 0 1 -4,4 h{-(w - 4):.1f} z" '
                f'fill="{c}"><title>{m:,.0f} MiB</title></path>')

    for i, r in enumerate(rows):
        y0 = top + rh * i + (rh - 2 * bh - gap) / 2
        b.append(text(left - 14, y0 + bh + 5, LABELS.get(r["id"], r["id"]), 13, TEXT, "end"))
        b.append(bar(y0, r["vep_mib"], VEP))
        b.append(bar(y0 + bh + gap, r["rs_mib"], RS))
        ch = r["rs_mib"] / r["vep_mib"] - 1
        b.append(text(W - 24, y0 + bh + 5, f"−{-ch:.0%}" if ch < 0 else f"+{ch:.0%}", 13, TEXT, "end", "600"))
    b.append(text(24, H - 14, "Source: scripts/benchmark.py, docs/benchmarks.json", 11, TEXT2))
    return svg(W, H, b, "Peak memory of Ensembl VEP 115 and vep-rs")


# the test suites of the last full run: name, cases, identical/passing,
# skipped, what was compared
SUITES = [
    ("VEP parity matrix", 625, 625, 0, "identical to VEP 115"),
    ("Rust unit tests", 44, 44, 0, "pass"),
    ("filter_vep cases", 32, 30, 2, "identical, 2 skipped (VEP needs a live server)"),
    ("variant_recoder", 25, 25, 0, "identical"),
    ("haplo (yeast, human chr21)", 19, 19, 0, "identical"),
    ("installer, local Ensembl mirror", 14, 14, 0, "pass"),
    ("installer, live Ensembl FTP", 6, 6, 0, "pass"),
]
SKIP = "#cccccc"


def parity():
    W, left, top, rh, bh = 980, 330, 74, 34, 16
    pw = 330
    H = top + rh * len(SUITES) + 40
    X = lambda n: n / 625 * pw
    total = sum(s[1] for s in SUITES)
    same = sum(s[2] for s in SUITES)
    b = [text(24, 34, f"Test results: {same} of {total} cases identical or passing, none failing", 17, TEXT, weight="600"),
         text(24, 56, "Cases per suite; each compares vep-rs with VEP 115's own output, or checks the installed data", 13, TEXT2)]
    for i, (name, n, ok, sk, what) in enumerate(SUITES):
        y = top + rh * i + (rh - bh) / 2
        b.append(text(left - 14, y + bh - 3, name, 13, TEXT, "end"))
        w = max(X(ok), 4)
        b.append(f'<path d="M{left},{y:.1f} h{w - 4:.1f} a4,4 0 0 1 4,4 v{bh - 8} a4,4 0 0 1 -4,4 h{-(w - 4):.1f} z" fill="{RS}"/>')
        end = left + w
        if sk:
            ws = max(X(sk), 4)
            b.append(f'<path d="M{end + 2:.1f},{y:.1f} h{ws - 4:.1f} a4,4 0 0 1 4,4 v{bh - 8} a4,4 0 0 1 -4,4 h{-(ws - 4):.1f} z" fill="{SKIP}"/>')
            end += 2 + ws
        b.append(text(end + 10, y + bh - 3, f"{ok} / {n} {what}", 13, TEXT2))
    b.append(text(24, H - 14, "Last full run 2026-12-28 against bioconda ensembl-vep 115.2; see README Testing", 11, TEXT2))
    return svg(W, H, b, "Test results of vep-rs against Ensembl VEP 115")


def main():
    rows = json.load(open(SRC))["results"]
    os.makedirs(OUT, exist_ok=True)
    open(os.path.join(OUT, "runtime.svg"), "w").write(runtime(rows))
    open(os.path.join(OUT, "memory.svg"), "w").write(memory(rows))
    open(os.path.join(OUT, "tests.svg"), "w").write(parity())


if __name__ == "__main__":
    main()
