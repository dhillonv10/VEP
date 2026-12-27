#!/usr/bin/env bash
# Run real VEP 115 over tests/matrix.txt. Usage: truth_matrix.sh VEP_ENV_BIN [name-regex] [jobs]
# Arguments are shell words (quotes allowed); STATSFILE becomes the stats path.
set -uo pipefail
E=$1; PAT=${2:-.}; JOBS=${3:-3}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
# bioconda's Sereal::Decoder needs libzstd preloaded (Sereal caches)
ZSTD=$(ls "$E"/../lib/libzstd.so.1 2>/dev/null || true)
cd "$ROOT/testdata"; mkdir -p truth/matrix
. "$ROOT/scripts/matrix_bases.sh"
run() {
  local name=$1 input=$2 args=$3 src=$4
  [ -s truth/matrix/$name.out ] && return 0
  args=${args//STATSFILE/truth/matrix/$name.stats}
  # RUNDIR: a fresh directory per run, for files a plugin writes
  case "$args" in *RUNDIR*) rm -rf truth/matrix/$name.d; mkdir -p truth/matrix/$name.d; args=${args//RUNDIR/truth/matrix/$name.d} ;; esac
  # plugins come from a VEP_plugins checkout (VEP_PLUGINS=/path/to/VEP_plugins)
  case "$args" in *--plugin*) args="$args --dir_plugins ${VEP_PLUGINS:?set VEP_PLUGINS to a VEP_plugins checkout}" ;; esac
  # Perl hash order is pinned so plugins that depend on it give one answer
  eval "LD_PRELOAD=$ZSTD PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0 PATH=$E:\$PATH $E/perl $E/vep -i $input $src --force_overwrite $args -o truth/matrix/$name.out" > truth/matrix/$name.log 2>&1
  echo "done $name ($?)"
}
while IFS='|' read -r name input args base; do
  name=$(echo $name); input=$(echo $input); src=$(base_args "$(echo ${base:-})" truth)
  while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do sleep 0.5; done
  run "$name" "$input" "$args" "$src" &
done < <(grep -v '^#' "$ROOT/tests/matrix.txt" | grep -E "^($PAT)")
wait
