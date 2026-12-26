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

# Yeast VEP cache (same on-disk format as the human cache, 58 MB) for the
# cache-mode parity tests.
mkdir -p yeast && cd yeast
CBASE=$BASE/variation/indexed_vep_cache
[ -d saccharomyces_cerevisiae/115_R64-1-1 ] || curl -fsSL $CBASE/saccharomyces_cerevisiae_vep_115_R64-1-1.tar.gz | tar xz
[ -f genome.fa ] || curl -fsSL $BASE/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz | zcat > genome.fa
[ -f yeast.gff3.gz ] || curl -fsSL -o yeast.gff3.gz $BASE/gff3/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.115.gff3.gz
if [ ! -f yeast_syn.vcf ]; then
  python3 ../../scripts/make_synthetic.py genome.fa yeast.gff3.gz all_syn.vcf 7
  # a 3000-record sample keeps real VEP runs short
  (grep '^#' all_syn.vcf; grep -v '^#' all_syn.vcf | awk 'NR % 5 == 0') > yeast_syn.vcf
fi
cd ..
echo "yeast cache ready in $(pwd)/yeast"

# --custom sources (synthetic VCF, ClinVar subset, BED, bigWig); needs bgzip,
# tabix and the pyBigWig module
cd "$(dirname "$0")/../testdata" 2>/dev/null || true
if [ ! -f custom/score.bw ]; then
  python3 "$(dirname "$0")/make_custom_testdata.py" .
fi
