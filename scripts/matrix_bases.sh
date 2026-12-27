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
    *) echo "unknown matrix base $1" >&2; return 1 ;;
  esac
}
