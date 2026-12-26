#!/usr/bin/env bash
# Run vep-rs over tests/matrix.txt. Usage: rs_matrix.sh [name-regex]
set -uo pipefail
PAT=${1:-.}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="$ROOT/target/release/vep-rs"
cd "$ROOT/testdata"; mkdir -p rs/matrix
grep -v '^#' "$ROOT/tests/matrix.txt" | grep -E "^($PAT)" | while IFS='|' read -r name input args; do
  name=$(echo $name); input=$(echo $input)
  args=${args//STATSFILE/rs/matrix/$name.stats}
  t0=$(date +%s.%N)
  eval "\"$BIN\" -i $input --gff chr21.sorted.gff3.gz --fasta chr21.fa --force_overwrite --gff_vep_compat $args -o rs/matrix/$name.out" > rs/matrix/$name.log 2>&1
  rc=$?
  echo "$name exit=$rc $(echo "$(date +%s.%N) - $t0" | bc | cut -c1-5)s"
done
