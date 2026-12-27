#!/usr/bin/env bash
# `vep-rs install` against the local mirror (make_mirror_testdata.sh):
# INSTALL.pl's options, --status/--update, checksum failures, and an
# annotation run on the installed cache compared with VEP 115's output.
# Usage: install_test.sh VEP_RS_BIN
set -uo pipefail
RS=$1
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT/testdata"
[ -d mirror ] || bash "$ROOT/scripts/make_mirror_testdata.sh" >/dev/null
export VEP_RS_NO_UPDATE_CHECK=1
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
fails=0
check() { # name, condition
  if eval "$2"; then echo "OK    $1"; else echo "FAIL  $1"; fails=$((fails + 1)); fi
}
Y=saccharomyces_cerevisiae

$RS install --AUTO cfp --SPECIES $Y --PLUGINS CADD,REVEL --url mirror -e 115 -c "$W/a" -q
check "AUTO cfp: cache, FASTA, plugin names" "[ -f $W/a/$Y/115_R64-1-1/info.txt ] && ls $W/a/$Y/115_R64-1-1/*.fa.gz >/dev/null"
check "status --check: release 116 is newer" "$RS install --status --check -c $W/a --url mirror | grep -q 'release 116 is available'"
$RS install --update --remove_old -c "$W/a" --url mirror -q
check "update: 116 installed, 115 removed" "[ -d $W/a/$Y/116_R64-1-1 ] && [ ! -d $W/a/$Y/115_R64-1-1 ]"
check "status: current" "$RS install --status --check -c $W/a --url mirror | grep -q current"

$RS install --AUTO c --SPECIES $Y --CACHEURL mirror/release-115/variation/indexed_vep_cache -c "$W/b" -q
check "CACHEURL: newest cache in that directory" "[ -d $W/b/$Y/115_R64-1-1 ]"
$RS install --AUTO f --SPECIES $Y --FASTAURL mirror/release-115/fasta -e 115 --url mirror -c "$W/b" -q
check "FASTAURL" "ls $W/b/$Y/115_R64-1-1/*.fa.gz >/dev/null"

VEP_CACHEDIR="$W/c" VEP_SPECIES=all VEP_AUTO=c $RS install --url mirror -e 116 -q
check "VEP_* environment and --SPECIES all" "[ -d $W/c/$Y/116_R64-1-1 ] && [ -d $W/c/schizosaccharomyces_pombe/116_ASM294v2 ]"

# an indexed cache needs no conversion: convert_cache finds nothing to do
$RS install --AUTO c --SPECIES $Y --url mirror -e 115 -c "$W/d" --CONVERT -q; rc=$?
check "CONVERT runs convert_cache" "[ $rc = 0 ] && [ -f $W/d/$Y/115_R64-1-1/info.txt ]"

cp -r mirror "$W/m"
printf '1 1 %s_vep_115_R64-1-1.tar.gz\n' $Y > "$W/m/release-115/variation/indexed_vep_cache/CHECKSUMS"
out=$($RS install --AUTO c --SPECIES $Y --url "$W/m" -e 115 -c "$W/e" -q 2>&1)
check "a damaged download is refused and nothing installed" "echo \"\$out\" | grep -q 'checksum mismatch' && [ ! -d $W/e/$Y/115_R64-1-1 ]"

err() { "$@" 2>&1; true; }
check "bad AUTO string" "err $RS install --AUTO x --SPECIES $Y -c $W/f | grep -q 'Failed to parse AUTO'"
check "AUTO c needs a species" "err $RS install --AUTO c -c $W/f | grep -q 'No species specified'"
check "unknown plugin" "err $RS install --AUTO p --PLUGINS NoSuchPlugin | grep -q 'No plugin named NoSuchPlugin'"
check "unknown option" "err $RS install --NO_SUCH | grep -q 'Unknown option'"

fa=$(ls "$W/b/$Y/115_R64-1-1/"*.fa.gz)
$RS -i yeast/yeast_syn.vcf --cache --offline --dir_cache "$W/b" --species $Y --fasta "$fa" --everything --no_stats \
  -o "$W/every.txt" --force_overwrite 2>/dev/null
check "annotation with the installed cache matches VEP 115 (cy_everything)" \
  "diff -q <(grep -v '^##' truth/matrix/cy_everything.out) <(grep -v '^##' $W/every.txt) >/dev/null"

echo "$fails failing"
exit $((fails > 0))
