#!/usr/bin/env bash
# The otherfeatures (RefSeq) test database for --database --refseq and
# --merged: a copy of the yeast core database reshaped by
# scripts/otherfeatures_fixture.sql, on the MySQL server of
# make_db_testdata.sh and as a local copy installed through an HTTP mirror.
#
#   scripts/make_otherfeatures_testdata.sh MYSQL_CLIENT_DIR SOCKET
set -euo pipefail
B=${1:?mysql client directory}; SOCK=${2:?mysql socket}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CORE=saccharomyces_cerevisiae_core_115_4
DB=saccharomyces_cerevisiae_otherfeatures_115_4
my() { "$B/mysql" -S "$SOCK" -uroot "$@"; }
my -e "DROP DATABASE IF EXISTS $DB; CREATE DATABASE $DB"
"$B/mysqldump" -S "$SOCK" -uroot "$CORE" | my "$DB"
my "$DB" < "$ROOT/scripts/otherfeatures_fixture.sql"
echo "loaded $DB"
"$ROOT/scripts/mirror_install.sh" "$B" "$SOCK" "$DB" otherfeatures
