#!/usr/bin/env bash
# Caches converted by vep_convert_cache, for the yser/hser matrix bases:
#   testdata/convert/legacy  a pre-tabix copy of the yeast cache (N-M_var.gz)
#   testdata/convert/yperl   legacy, converted by Perl vep_convert_cache --sereal
#   testdata/convert/yrs     legacy, converted by vep-rs's vep_convert_cache --sereal
#   testdata/convert/hperl   the chr21 human cache, Perl --sereal (transcripts and regulation)
#   testdata/convert/hrs     the same, vep-rs
# Usage: make_convert_testdata.sh VEP_ENV_BIN VEP_CONVERT_CACHE_RS
set -euo pipefail
E=$1; RS=$2
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
T=$ROOT/testdata/convert
rm -rf "$T"; mkdir -p "$T/legacy/saccharomyces_cerevisiae"
python3 "$ROOT/scripts/make_convert_testdata.py" "$ROOT/testdata/yeast/saccharomyces_cerevisiae/115_R64-1-1" "$T/legacy/saccharomyces_cerevisiae/115_R64-1-1"
cp -r "$T/legacy" "$T/yperl"; cp -r "$T/legacy" "$T/yrs"
# Sereal::Decoder/Encoder in bioconda need libzstd preloaded
ZSTD=$(ls "$E"/../lib/libzstd.so.1 2>/dev/null || true)
LD_PRELOAD=$ZSTD PATH=$E:$PATH "$E/perl" "$E/vep_convert_cache" --dir "$T/yperl" --species all --version all --sereal -q
"$RS" --dir "$T/yrs" --species all --version all --sereal -q
# the human cache is already tabix-indexed: --sereal only. The copies hard-link
# the cache's files (new files are written beside them) but not info.txt,
# which the converters rewrite. testdata/hcache may be a symlink: -L copies
# what it points to, never the link itself.
for d in hperl hrs; do
  cp -alL "$ROOT/testdata/hcache/." "$T/$d"; rm -f "$T/$d/stream.log"
  for f in "$T/$d"/*/*/info.txt; do cp --remove-destination "$(readlink -f "$ROOT/testdata/hcache")/${f#$T/$d/}" "$f"; done
done
LD_PRELOAD=$ZSTD PATH=$E:$PATH "$E/perl" "$E/vep_convert_cache" --dir "$T/hperl" --species all --version all --sereal -q
"$RS" --dir "$T/hrs" --species all --version all --sereal -q
# Perl prefixes variation_cols with "chr" again and repeats var_type when the
# variants were already tabix-indexed; undo that so the Perl copy is usable
V=$T/hperl/homo_sapiens/115_GRCh38
sed -i 's/^variation_cols\tchr,chr,/variation_cols\tchr,/' "$V/info.txt"
awk '!(/^var_type/ && seen++)' "$V/info.txt" > "$V/info.txt.tmp" && mv "$V/info.txt.tmp" "$V/info.txt"
