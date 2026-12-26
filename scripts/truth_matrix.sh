#!/usr/bin/env bash
# Run real VEP 115 over tests/matrix.txt. Usage: truth_matrix.sh VEP_ENV_BIN [name-regex] [jobs]
set -uo pipefail
E=$1; PAT=${2:-.}; JOBS=${3:-3}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT/testdata"; mkdir -p truth/matrix
grep -v '^#' "$ROOT/tests/matrix.txt" | grep -E "^($PAT)" | while IFS='|' read -r name input args; do
  name=$(echo $name); input=$(echo $input)
  args=${args//STATSFILE/truth/matrix/$name.stats}
  echo "$name|$input|$args"
done | xargs -P "$JOBS" -d '\n' -I{} bash -c '
  IFS="|" read -r name input args <<< "{}"
  [ -s truth/matrix/$name.out ] && exit 0
  PATH='"$E"':$PATH '"$E"'/perl '"$E"'/vep -i $input --gff chr21.sorted.gff3.gz --fasta chr21.fa --force_overwrite $args -o truth/matrix/$name.out > truth/matrix/$name.log 2>&1
  echo "done $name ($?)"'
