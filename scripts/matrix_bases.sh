# Annotation sources for the parity matrix, by the optional 4th field of a
# tests/matrix.txt line. Usage: base_args BASE truth|rs
base_args() {
  case "${1:-gff21}" in
    gff21)
      if [ "$2" = rs ]; then echo "--gff chr21.sorted.gff3.gz --fasta chr21.fa --gff_vep_compat"
      else echo "--gff chr21.sorted.gff3.gz --fasta chr21.fa"; fi ;;
    yeast)
      echo "--cache --offline --dir_cache yeast --species saccharomyces_cerevisiae --fasta yeast/genome.fa" ;;
    yeast_nofa)
      echo "--cache --offline --dir_cache yeast --species saccharomyces_cerevisiae" ;;
    h21)
      echo "--cache --offline --dir_cache hcache --fasta chr21.fa" ;;
    h21_nofa)
      echo "--cache --offline --dir_cache hcache" ;;
    # --database: a MySQL server holding the yeast 115 core and variation
    # databases (scripts/make_db_testdata.sh); ydbl reads the local copies
    # made by vep-rs db install instead (Perl truth still uses the server)
    ydb)
      echo "--database --host ${VEP_TEST_DB_HOST:-127.0.0.1} --port ${VEP_TEST_DB_PORT:-3306} --user ${VEP_TEST_DB_USER:-ens} --species saccharomyces_cerevisiae" ;;
    # the cache, online: ID/HGVS/SPDI input still goes to the server
    yeast_online)
      echo "--cache --dir_cache yeast --fasta yeast/genome.fa --host ${VEP_TEST_DB_HOST:-127.0.0.1} --port ${VEP_TEST_DB_PORT:-3306} --user ${VEP_TEST_DB_USER:-ens} --species saccharomyces_cerevisiae" ;;
    # the same databases named by a --registry file (make_db_testdata.sh)
    yreg)
      echo "--database --registry yeast/registry.pm --species saccharomyces_cerevisiae" ;;
    ydbl)
      if [ "$2" = rs ]; then echo "--database --dir ydb --species saccharomyces_cerevisiae"
      else base_args ydb truth; fi ;;
    # caches converted by vep_convert_cache --sereal (make_convert_testdata.sh):
    # each side reads the copy its own converter wrote
    yser)
      if [ "$2" = rs ]; then echo "--cache --offline --dir_cache convert/yrs --species saccharomyces_cerevisiae --fasta yeast/genome.fa"
      else echo "--cache --offline --dir_cache convert/yperl --species saccharomyces_cerevisiae --fasta yeast/genome.fa"; fi ;;
    hser)
      if [ "$2" = rs ]; then echo "--cache --offline --dir_cache convert/hrs --fasta chr21.fa"
      else echo "--cache --offline --dir_cache convert/hperl --fasta chr21.fa"; fi ;;
    *) echo "unknown matrix base $1" >&2; return 1 ;;
  esac
}

# Remote files (--custom and plugin data over HTTP): testdata served on
# 127.0.0.1:18766 while the matrix runs
if ! (exec 3<>/dev/tcp/127.0.0.1/18766) 2>/dev/null; then
  python3 "$ROOT/scripts/range_server.py" 18766 . >/dev/null 2>&1 &
  MATRIX_HTTP_PID=$!
  disown $MATRIX_HTTP_PID
  trap 'kill $MATRIX_HTTP_PID ${MATRIX_FTP_PID:-} 2>/dev/null' EXIT
  for _ in 1 2 3 4 5 6 7 8 9 10; do (exec 3<>/dev/tcp/127.0.0.1/18766) 2>/dev/null && break; sleep 0.2; done
fi
# ftp:// sources: the same files over FTP on 127.0.0.1:18767 (pyftpdlib)
if ! (exec 3<>/dev/tcp/127.0.0.1/18767) 2>/dev/null && python3 -c 'import pyftpdlib' 2>/dev/null; then
  python3 "$ROOT/scripts/ftp_server.py" 18767 . >/dev/null 2>&1 &
  MATRIX_FTP_PID=$!
  disown $MATRIX_FTP_PID
  trap 'kill ${MATRIX_HTTP_PID:-} $MATRIX_FTP_PID 2>/dev/null' EXIT
  for _ in 1 2 3 4 5 6 7 8 9 10; do (exec 3<>/dev/tcp/127.0.0.1/18767) 2>/dev/null && break; sleep 0.2; done
fi
# genotype VCF collections of the LD plugin configs (scripts/make_ld_testdata.py)
export ENSEMBL_VARIATION_VCF_CONFIG_FILE="$PWD/yeast/ld/vcf_config.json"
