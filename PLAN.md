# vep-rs: full Rust port of Ensembl VEP

Goal: a single static binary that does everything Ensembl VEP 115 does, with
no Perl, htslib, BioPerl, DBI or other external programs at run time. The
only setup step is downloading reference data (FASTA + annotation or cache).

Every phase is checked against real VEP 115 output (`scripts/run_truth.sh`,
`scripts/compare.py`). No phase is finished while any feature in it is
missing.

## Phase 1: core consequence engine (in progress)
- VCF input with VEP allele normalisation and minimisation
- GFF3/GTF + FASTA transcript models (`--gff_vep_compat` reproduces VEP's
  feature-type whitelist)
- Ensembl TranscriptMapper semantics (cDNA/CDS/peptide, insertions, gaps)
- All SO transcript consequences, codons, amino acids, exon/intron numbers
- HGVSc/HGVSp with VEP's 3' shifting
- VCF CSQ output with VEP's field ordering

## Phase 2: run modes and outputs
pick/per_gene/flag_pick/most_severe/summary and all pick orders,
coding_only/no_intergenic/distance/biotype filters, check_ref, allele_number,
HGVSg, SPDI, GA4GH VRS, shift_3prime/shift_genomic, minimal, total_length,
individual genotypes, everything; default tab, JSON and VCF output; stats;
parallelism; all input formats (VCF, ensembl, HGVS, IDs, region, SPDI);
structural variants; full filter_vep port.

## Phase 3: cache, installer, database
Native reader for the official VEP cache (Storable/Sereal), SIFT/PolyPhen,
regulatory/motif features, colocated variants and frequencies
(check_existing, af_*, pubmed, var_synonyms); `vep-rs install` replacing
INSTALL.pl; live Ensembl MySQL database mode.

## Phase 4: custom annotations and plugins
--custom VCF/BED/GFF/GTF/bigWig (native bgzip/tabix/bigWig), and the VEP
plugins (dbNSFP, CADD, SpliceAI, REVEL, AlphaMissense, LoFtool, LOFTEE,
dbscSNV, MaxEntScan, UTRAnnotator, NMD, Phenotypes, Conservation, ...).

## Phase 5: parity tests, benchmarks, README

## Test data
`scripts/fetch_testdata.sh` downloads Ensembl 115 chr21 GFF3 + FASTA and
ClinVar, and builds the synthetic set. `scripts/run_truth.sh` regenerates
truth with real VEP (bioconda `ensembl-vep=115`).

## Parity log
| date | set | entries | identical | vep-rs time | VEP time |
|------|-----|---------|-----------|-------------|----------|
| 2026-12-26 | synthetic21 (26,422 vars) | 501,766 | 98.848% | 4.2 s | 8 m 01 s |
| 2026-12-26 | clinvar21 (52,000 vars) | 890,358 | 99.919% | 5.7 s | 14 m 24 s |
| 2026-12-26 | synthetic21, --gff_vep_compat | 501,766 | 100.000% | 4.5 s | 8 m 01 s |
| 2026-12-26 | clinvar21, --gff_vep_compat | 890,358 | 100.000% | 6.3 s | 14 m 24 s |

## VEP quirks reproduced only under --gff_vep_compat
- GFF feature-type whitelist: transcripts under `ncRNA_gene`,
  `unconfirmed_transcript` etc. are dropped by VEP.
- GFF/GTF translations always get version 1 (BaseGXF.pm `-VERSION => 1`),
  so HGVSp uses `ENSPxxx.1`; by default vep-rs uses the CDS `version`.
- Minus-strand UTR sequences are read from the mirror-image interval of
  the transcript span (`_generic_utr` + FASTA-backed reverse-strand
  feature slice). This corrupts fsTer/extTer counts and the start/stop
  codon predicates that edit the UTR; by default vep-rs uses the real UTR.
