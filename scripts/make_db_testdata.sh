#!/usr/bin/env bash
# Test data for the --database configs of tests/matrix.txt (bases ydb, ydbl).
#
#   scripts/make_db_testdata.sh MYSQL_CLIENT_DIR SOCKET
#
# 1. Loads the yeast release 115 core and variation dumps from the Ensembl
#    FTP site into a MySQL 8.4 server (started with --local-infile=1,
#    --sql-mode="" and --mysql-native-password=ON, so that Perl's DBD::mysql
#    can log in), as the user `ens` with an empty password.
# 2. Makes the local copies vep-rs reads when no --host is given:
#    testdata/ydb/ensembl_db/*.sqlite (vep-rs db install).
# 3. Writes testdata/yeast/db1k.vcf (every 14th line of all_syn.vcf).
#
# The yeast variation database names each chromosome in four coordinate
# systems. Perl VEP looks variants up by a name -> seq_region_id hash in
# which the last row wins, an id with no variants, so Perl's --database
# finds no known variants for yeast at all. The server copy therefore drops
# the unused duplicates (coord_system_id 3-5; no table refers to them), so
# that Perl gives a usable truth; vep-rs uses the core's seq_region_id and
# finds the variants either way.
set -euo pipefail
B=${1:?mysql client directory}; SOCK=${2:?mysql socket}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
BASE=https://ftp.ensembl.org/pub/release-115/mysql
WORK=${WORK:-$ROOT/testdata/mysql_dumps}
my() { "$B/mysql" -S "$SOCK" -uroot "$@"; }
my -e "CREATE USER IF NOT EXISTS 'ens'@'%' IDENTIFIED WITH mysql_native_password BY ''; GRANT ALL ON *.* TO 'ens'@'%'"
for db in saccharomyces_cerevisiae_core_115_4 saccharomyces_cerevisiae_variation_115_4; do
  d=$WORK/$db; mkdir -p "$d"; cd "$d"
  curl -sf -O "$BASE/$db/CHECKSUMS"
  curl -sf -O "$BASE/$db/$db.sql.gz"
  for f in $(awk '{print $3}' CHECKSUMS | grep 'txt.gz$'); do [ -s "$f" ] || curl -sf --retry 4 -O "$BASE/$db/$f"; done
  my -e "DROP DATABASE IF EXISTS $db; CREATE DATABASE $db"
  zcat "$db.sql.gz" | my "$db"
  for f in *.txt.gz; do
    t=${f%.txt.gz}; zcat "$f" > "$d/$t.txt"
    my --local-infile=1 "$db" -e "LOAD DATA LOCAL INFILE '$d/$t.txt' INTO TABLE \`$t\` CHARACTER SET latin1"
    rm "$d/$t.txt"
  done
  echo "loaded $db"
done
my saccharomyces_cerevisiae_variation_115_4 -e "DELETE FROM seq_region WHERE coord_system_id IN (3,4,5)"
"$ROOT/target/release/vep-rs" db install --species saccharomyces_cerevisiae --release 115 --dir "$ROOT/testdata/ydb"
awk 'NR%14==1' "$ROOT/testdata/yeast/all_syn.vcf" > "$ROOT/testdata/yeast/db1k.vcf"
