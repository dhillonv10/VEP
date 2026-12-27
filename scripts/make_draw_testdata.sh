#!/usr/bin/env bash
# Draw plugin inputs: a few SVs, and small variants without IDs.
set -euo pipefail
cd "$(dirname "$0")/../testdata"
mkdir -p plugins/draw
(grep "^#" sv21.vcf; grep -v "^#" sv21.vcf | awk 'NR%20==1') > plugins/draw/sv.vcf
(grep "^#" mixed21.vcf; grep -v "^#" mixed21.vcf | awk 'NR%150==3' | awk 'BEGIN{OFS="\t"} {$3="."; print}') > plugins/draw/noid.vcf
