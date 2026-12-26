#!/usr/bin/env bash
# Compare filter_vep (Perl, VEP 115) with the Rust port over tests/filter_cases.txt.
# Usage: filter_compare.sh VEP_ENV_BIN [name-regex]
set -uo pipefail
E=$1; PAT=${2:-.}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT/testdata"; mkdir -p truth/filter rs/filter
bad=0
while IFS='|' read -r name input args; do
  name=$(echo $name); input=$(echo $input)
  [ -s truth/filter/$name.out ] || eval "PATH=$E:\$PATH $E/perl $E/filter_vep -i $input $args -o truth/filter/$name.out --force_overwrite" > truth/filter/$name.stdout 2>truth/filter/$name.err
  eval "$ROOT/target/release/filter_vep -i $input $args -o rs/filter/$name.out --force_overwrite" > rs/filter/$name.stdout 2>rs/filter/$name.err
  if grep -q "Cannot connect to the Ensembl MySQL" truth/filter/$name.err 2>/dev/null; then
    echo "$name SKIP (VEP needs a database connection; vep-rs uses its built-in ontology)"; continue
  fi
  if cmp -s truth/filter/$name.out rs/filter/$name.out && cmp -s truth/filter/$name.stdout rs/filter/$name.stdout; then
    echo "$name OK ($(grep -vc '^#' truth/filter/$name.out) lines)"
  else
    echo "$name DIFF"; bad=$((bad+1))
  fi
done < <(grep -v '^#' "$ROOT/tests/filter_cases.txt" | grep -E "^($PAT)")
echo "$bad failing"
