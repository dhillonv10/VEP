#!/usr/bin/env bash
# Run vep-rs over tests/matrix.txt. Usage: rs_matrix.sh [name-regex]
set -uo pipefail
PAT=${1:-.}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BIN="${VEP_RS_BIN:-$ROOT/target/release/vep-rs}"
export VEP_RS_NO_UPDATE_CHECK=1
cd "$ROOT/testdata"; mkdir -p rs/matrix
. "$ROOT/scripts/matrix_bases.sh"
grep -v '^#' "$ROOT/tests/matrix.txt" | grep -E "^($PAT)" | while IFS='|' read -r name input args base; do
  name=$(echo $name); input=$(echo $input); src=$(base_args "$(echo ${base:-})" rs)
  args=${args//STATSFILE/rs/matrix/$name.stats}
  case "$args" in *RUNDIR*) rm -rf rs/matrix/$name.d; mkdir -p rs/matrix/$name.d; args=${args//RUNDIR/rs/matrix/$name.d} ;; esac
  rm -f rs/matrix/$name.out rs/matrix/$name.out_warnings.txt
  t0=$(date +%s.%N)
  eval "\"$BIN\" -i $input $src --force_overwrite $args -o rs/matrix/$name.out" > rs/matrix/$name.log 2>&1
  rc=$?
  echo "$name exit=$rc $(echo "$(date +%s.%N) - $t0" | bc | cut -c1-5)s"
done
