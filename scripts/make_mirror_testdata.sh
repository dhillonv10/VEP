#!/usr/bin/env bash
# A local mirror of the parts of the Ensembl FTP site that `vep-rs install`
# reads, built from the yeast test cache, for testing the installer offline:
#   testdata/mirror/release-115/variation/indexed_vep_cache/  cache tarball + CHECKSUMS
#   testdata/mirror/release-115/fasta/saccharomyces_cerevisiae/dna/  FASTA + CHECKSUMS
#   testdata/mirror/release-116/...  the same data as a newer release
# Checksums are BSD sums (`sum`), as Ensembl publishes them.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
T=$ROOT/testdata/mirror
SRC=$ROOT/testdata/yeast/saccharomyces_cerevisiae/115_R64-1-1
rm -rf "$T"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for rel in 115 116; do
  c=$T/release-$rel/variation/indexed_vep_cache
  f=$T/release-$rel/fasta/saccharomyces_cerevisiae/dna
  mkdir -p "$c" "$f" "$work/$rel/saccharomyces_cerevisiae"
  # the cache as Ensembl ships it: no files written by earlier runs
  dst=$work/$rel/saccharomyces_cerevisiae/${rel}_R64-1-1
  cp -r "$SRC" "$dst"
  find "$dst" \( -name transcript_coords.txt -o -name '*.sereal' -o -name '.vep_rs*' -o -name '*.fa*' \) -exec rm -rf {} +
  sed -i "s/^version\t.*/version\t$rel/" "$work/$rel/saccharomyces_cerevisiae/${rel}_R64-1-1/info.txt" 2>/dev/null || true
  tar -C "$work/$rel" -czf "$c/saccharomyces_cerevisiae_vep_${rel}_R64-1-1.tar.gz" saccharomyces_cerevisiae
  # a second species, so listings have a choice
  mkdir -p "$work/$rel/x/schizosaccharomyces_pombe/${rel}_ASM294v2"
  printf 'species\tschizosaccharomyces_pombe\nassembly\tASM294v2\n' > "$work/$rel/x/schizosaccharomyces_pombe/${rel}_ASM294v2/info.txt"
  tar -C "$work/$rel/x" -czf "$c/schizosaccharomyces_pombe_vep_${rel}_ASM294v2.tar.gz" schizosaccharomyces_pombe
  (cd "$c" && for x in *.tar.gz; do echo "$(sum < "$x") $x"; done > CHECKSUMS)
  gzip -c "$ROOT/testdata/yeast/genome.fa" > "$f/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz"
  (cd "$f" && for x in *.fa.gz; do echo "$(sum < "$x") $x"; done > CHECKSUMS)
done
echo "mirror in $T"
