#!/usr/bin/env bash
# End-to-end check against the live Ensembl FTP (needs network, ~400 MB):
# installs the newest yeast VEP cache, FASTA and core/variation databases
# with vep-rs, then annotates the same variants from the cache and from the
# local database copy and requires the outputs to be identical, and the
# FASTA's .gzi to be one htslib can read through (when samtools is given).
#
#   scripts/live_ensembl_test.sh VEP_RS_BIN [WORK_DIR] [SAMTOOLS]
set -uo pipefail
RS=${1:?vep-rs binary}; WORK=${2:-$(mktemp -d)}; SAMTOOLS=${3:-}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
IN="$ROOT/testdata/yeast/yeast_syn.vcf"
fail=0
check() { if eval "$2"; then echo "OK    $1"; else echo "FAIL  $1"; fail=1; fi; }

rm -rf "$WORK/cache" "$WORK/db"
"$RS" install --AUTO cf --SPECIES saccharomyces_cerevisiae -c "$WORK/cache" -q
check "install cache and FASTA" '[ $? = 0 ] && ls "$WORK"/cache/saccharomyces_cerevisiae/*/info.txt > /dev/null'
FA=$(ls "$WORK"/cache/saccharomyces_cerevisiae/*/*.fa.gz | head -1)
VER=$(basename "$(dirname "$FA")" | cut -d_ -f1)
if [ -n "$SAMTOOLS" ]; then
  check "FASTA readable through its .gzi" '"$SAMTOOLS" faidx "$FA" V:270-280 2>/dev/null | grep -q "^TCCAACTTCTC$"'
fi
"$RS" db install --species saccharomyces_cerevisiae --dir "$WORK/db" --quiet
check "db install core and variation" '[ $? = 0 ] && [ $(ls "$WORK"/db/ensembl_db/*.sqlite | wc -l) = 2 ]'
COMMON="-i $IN --species saccharomyces_cerevisiae --hgvs --check_existing --no_stats --force_overwrite"
"$RS" $COMMON --cache --offline --dir_cache "$WORK/cache" --cache_version "$VER" --fasta "$FA" -o "$WORK/cache.txt" 2> "$WORK/cache.err"
"$RS" $COMMON --database --dir "$WORK/db" -o "$WORK/db.txt" 2> "$WORK/db.err"
check "cache and database annotation identical" \
  'n=$(grep -vc "^#" "$WORK/cache.txt"); [ "$n" -gt 1000 ] && cmp -s <(grep -v "^#" "$WORK/cache.txt" | sort) <(grep -v "^#" "$WORK/db.txt" | sort)'
check "no N reference bases in HGVSc" '! grep -q "c\.[0-9_]*N>" "$WORK/cache.txt"'
"$RS" db status --dir "$WORK/db" --check > "$WORK/status.txt" 2>&1
check "db status --check: current" 'grep -qi "current" "$WORK/status.txt"'
echo "work directory: $WORK"
exit $fail
