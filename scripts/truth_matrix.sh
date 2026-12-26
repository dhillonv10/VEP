#!/usr/bin/env bash
# Run real VEP 115 over tests/matrix.txt. Usage: truth_matrix.sh VEP_ENV_BIN [name-regex] [jobs]
# Arguments are shell words (quotes allowed); STATSFILE becomes the stats path.
set -uo pipefail
E=$1; PAT=${2:-.}; JOBS=${3:-3}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT/testdata"; mkdir -p truth/matrix
run() {
  local name=$1 input=$2 args=$3
  [ -s truth/matrix/$name.out ] && return 0
  args=${args//STATSFILE/truth/matrix/$name.stats}
  eval "PATH=$E:\$PATH $E/perl $E/vep -i $input --gff chr21.sorted.gff3.gz --fasta chr21.fa --force_overwrite $args -o truth/matrix/$name.out" > truth/matrix/$name.log 2>&1
  echo "done $name ($?)"
}
while IFS='|' read -r name input args; do
  name=$(echo $name); input=$(echo $input)
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 0.5; done
  run "$name" "$input" "$args" &
done < <(grep -v '^#' "$ROOT/tests/matrix.txt" | grep -E "^($PAT)")
wait
