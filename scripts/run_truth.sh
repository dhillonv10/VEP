#!/usr/bin/env bash
# Produce reference output with real Ensembl VEP 115 (installed via
# micromamba/bioconda) for parity testing. Only needed to regenerate truth.
# Usage: scripts/run_truth.sh /path/to/vep-env/bin input.vcf out.vcf
set -euo pipefail
E=$1; IN=$2; OUT=$3
cd "$(dirname "$0")/../testdata"
if [ ! -f chr21.sorted.gff3.gz ]; then
  zcat Homo_sapiens.GRCh38.115.chromosome.21.gff3.gz | grep -v '^#' | sort -k1,1 -k4,4n -k5,5n -t$'\t' | "$E/bgzip" -c > chr21.sorted.gff3.gz
  "$E/tabix" -p gff chr21.sorted.gff3.gz
fi
PATH=$E:$PATH "$E/perl" "$E/vep" -i "$IN" --gff chr21.sorted.gff3.gz --fasta chr21.fa \
  --vcf --hgvs --symbol --canonical --biotype --numbers --mane --protein --variant_class \
  --force_overwrite --no_stats -o "$OUT"
