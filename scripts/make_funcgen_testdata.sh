#!/usr/bin/env bash
# The regulation (funcgen) test database for --database --regulatory.
# Ensembl makes none for yeast, so scripts/funcgen_fixture.sql fills the
# human release 115 funcgen schema with synthetic rows.
#
#   scripts/make_funcgen_testdata.sh MYSQL_CLIENT_DIR SOCKET
#
# 1. Loads it into the MySQL server of make_db_testdata.sh as
#    saccharomyces_cerevisiae_funcgen_115_4 (Perl truth; the Perl API also
#    needs Role::Tiny, which the bioconda VEP package lacks:
#    micromamba install -n vep -c conda-forge perl-role-tiny).
# 2. Installs the local copy through an HTTP mirror of it
#    (scripts/mirror_install.sh).
set -euo pipefail
B=${1:?mysql client directory}; SOCK=${2:?mysql socket}
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DB=saccharomyces_cerevisiae_funcgen_115_4
WORK=${WORK:-$ROOT/testdata/mysql_dumps}
my() { "$B/mysql" -S "$SOCK" -uroot "$@"; }
mkdir -p "$WORK"
SCHEMA=$WORK/homo_sapiens_funcgen_115_38.sql.gz
[ -s "$SCHEMA" ] || curl -sf -o "$SCHEMA" https://ftp.ensembl.org/pub/release-115/mysql/homo_sapiens_funcgen_115_38/homo_sapiens_funcgen_115_38.sql.gz
my -e "DROP DATABASE IF EXISTS $DB; CREATE DATABASE $DB"
zcat "$SCHEMA" | my "$DB"
my "$DB" < "$ROOT/scripts/funcgen_fixture.sql"
echo "loaded $DB"
"$ROOT/scripts/mirror_install.sh" "$B" "$SOCK" "$DB" funcgen
