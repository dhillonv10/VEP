#!/usr/bin/env bash
# GeneSplicer plugin test data: the human training directory (and, for the
# Perl truth runs, the genesplicer binary) from a GeneSplicer install
# (bioconda's genesplicer package: GS=$PREFIX/share/genesplicer-1.0-1), and
# an input of chr21 variants near splice sites.
# Usage: make_genesplicer_testdata.sh GS_DIR GENESPLICER_BINARY
set -euo pipefail
GS=$1; BIN=$2
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
D="$ROOT/testdata/plugins/genesplicer"
mkdir -p "$D"
rm -rf "$D/human"; cp -r "$GS/human" "$D/human"
cp "$BIN" "$D/genesplicer"
# a training directory without its trees, for the error paths
rm -rf "$D/broken"; mkdir -p "$D/broken"; cp "$GS/human/config_file" "$D/broken/"
{
  grep '^#' "$ROOT/testdata/clinvar21.vcf"
  grep -v '^#' "$ROOT/testdata/clinvar21.vcf" | grep -i 'splice' | awk 'NR % 7 == 1' | head -250
  grep -v '^#' "$ROOT/testdata/mixed21.vcf" | head -150
} | awk '/^#/ {print; next} {print | "sort -k1,1 -k2,2n"}' > "$D/input.vcf"
