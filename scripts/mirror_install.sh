#!/usr/bin/env bash
# Dumps a database of the test MySQL server as an Ensembl FTP-style mirror
# (CHECKSUMS, schema, one .txt.gz per table), serves it over HTTP and
# installs the local SQLite copy from it with vep-rs db install, so the
# installer's path is exercised as for a real Ensembl release.
#
#   scripts/mirror_install.sh MYSQL_CLIENT_DIR SOCKET DB GROUP
set -euo pipefail
B=${1:?mysql client directory}; SOCK=${2:?mysql socket}; DB=${3:?database}; GROUP=${4:?group}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
WORK=${WORK:-$ROOT/testdata/mysql_dumps}
M=$WORK/mirror/release-115/mysql/$DB
rm -rf "$M"; mkdir -p "$M"; chmod 777 "$M"
"$B/mysqldump" -S "$SOCK" -uroot --no-data "$DB" | gzip -n > "$M/$DB.sql.gz"
"$B/mysqldump" -S "$SOCK" -uroot --tab="$M" "$DB"
rm -f "$M"/*.sql
( cd "$M"; for f in *.txt; do gzip -n "$f"; done
  for f in *.txt.gz "$DB.sql.gz"; do echo "$(sum "$f" | awk '{print $1, $2}') $f"; done > CHECKSUMS )
PORT=${PORT:-18765}
python3 -m http.server "$PORT" --bind 127.0.0.1 --directory "$WORK/mirror" > /dev/null 2>&1 &
SERVER=$!
trap 'kill $SERVER' EXIT
sleep 1
no_proxy=127.0.0.1 NO_PROXY=127.0.0.1 "$ROOT/target/release/vep-rs" db install --species saccharomyces_cerevisiae \
  --groups "$GROUP" --release 115 --url "http://127.0.0.1:$PORT" --dir "$ROOT/testdata/ydb"
