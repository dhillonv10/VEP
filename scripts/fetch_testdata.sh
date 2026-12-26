#!/usr/bin/env bash
# Download the chr21 reference data used by the parity tests into testdata/.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p testdata && cd testdata
BASE=https://ftp.ensembl.org/pub/release-115
[ -f Homo_sapiens.GRCh38.115.chromosome.21.gff3.gz ] || curl -fsSLO $BASE/gff3/homo_sapiens/Homo_sapiens.GRCh38.115.chromosome.21.gff3.gz
[ -f Homo_sapiens.GRCh38.dna.chromosome.21.fa.gz ] || curl -fsSLO $BASE/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.21.fa.gz
[ -f chr21.fa ] || zcat Homo_sapiens.GRCh38.dna.chromosome.21.fa.gz > chr21.fa
[ -f clinvar.vcf.gz ] || curl -fsSL -o clinvar.vcf.gz https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
if [ ! -f clinvar21.vcf ]; then
  zcat clinvar.vcf.gz | awk '/^#/ || $1=="21"' > clinvar21.vcf
fi
[ -f synthetic21.vcf ] || python3 ../scripts/make_synthetic.py chr21.fa Homo_sapiens.GRCh38.115.chromosome.21.gff3.gz synthetic21.vcf 42
echo "test data ready in $(pwd)"
