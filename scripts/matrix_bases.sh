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
    *) echo "unknown matrix base $1" >&2; return 1 ;;
  esac
}
