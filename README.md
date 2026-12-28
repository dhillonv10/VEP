# vep-rs

A Rust port of the [Ensembl Variant Effect Predictor](https://www.ensembl.org/vep)
(VEP 115). It is one binary with no Perl, BioPerl, DBI, htslib or MySQL client,
and it calls no external programs. The only setup is downloading reference
data.

- Every VEP command-line option, input format and output format.
- Offline caches (VEP's own cache files, read natively), GFF3/GTF + FASTA,
  and database mode, against a MySQL server or local copies of the Ensembl
  databases.
- `--custom` VCF/BED/GFF/GTF/bigWig annotation, local or over HTTP(S).
- All 85 plugins of VEP_plugins 115. Those that ran external programs now
  have the program built in: GeneSplicer, LD (`ld_vcf`) and Draw (libgd).
- The other programs of the VEP package: `filter_vep`, `variant_recoder`,
  `haplo` (Haplosaurus), `vep_convert_cache` (Sereal and tabix conversion),
  and `vep-rs install` in place of `INSTALL.pl`.
- Output matches VEP 115 line for line on a 625-configuration parity
  matrix, plus 25 variant_recoder and 19 haplo configurations (see
  [Testing](#testing)). It runs 25 to 60 times faster on
  chromosome-scale annotation, and 5 to 135 times faster across all the
  benchmarks, with less memory (see [Benchmarks](#benchmarks)).

![Run time of Ensembl VEP 115 and vep-rs on ten tasks: vep-rs is 5 to 135 times faster, with identical output](docs/runtime.svg)

## Install

```bash
cargo build --release
```

This produces `target/release/vep-rs` and, under their VEP names,
`filter_vep`, `variant_recoder`, `haplo` and `vep_convert_cache` (also
reachable as `vep-rs variant_recoder`, `vep-rs haplo` and
`vep-rs convert_cache`). All are self-contained; copy them anywhere on
your `PATH`. Building needs only a
Rust toolchain (edition 2024). SQLite and TLS are compiled in, and system CA
certificates are used for HTTPS.

## Getting reference data

Pick one of these annotation sources.

**VEP cache (recommended).** These are the official Ensembl cache files,
which Perl VEP also reads:

```bash
vep-rs install --cache --fasta --species homo_sapiens --assembly GRCh38
vep-rs -i input.vcf -o out.vcf --vcf --cache --offline --fasta ~/.vep/homo_sapiens/115_GRCh38/*.fa.gz --everything
```

`vep-rs install` takes INSTALL.pl's options (`--AUTO cf`, `--SPECIES`,
`--ASSEMBLY`, `--CACHEDIR`, `--CACHE_VERSION`, `--CACHEURL`, `--FASTAURL`,
`--CONVERT`, `VEP_*` environment variables, species such as
`homo_sapiens_refseq` or `all`) and, run in a terminal with no options,
asks which caches to install as INSTALL.pl does. There is no API, BioPerl
or htslib step, and `--PLUGINS` only checks the names, since the plugins
are built in. Downloads are verified against Ensembl's checksums, the
source may be a local mirror (`--url /path/to/mirror`), and
`vep-rs install --status` / `--update` keep installed caches current.

**GFF3/GTF + FASTA:**

```bash
vep-rs -i input.vcf -o out.txt --gff genes.gff3.gz --fasta genome.fa
```

**Ensembl databases.** Use `--database` against a server (the default is
`ensembldb.ensembl.org`, with `--host/--port/--user/--password` or a
`--registry` file). Alternatively, keep local copies, which need no server:

```bash
vep-rs db install --species saccharomyces_cerevisiae      # core + variation
vep-rs db install --species homo_sapiens --regions 21     # only chr21 rows
vep-rs -i input.vcf -o out.txt --database --species saccharomyces_cerevisiae
```

FASTA may be plain or bgzipped. Missing `.fai`/`.gzi` indexes are created
the way `samtools faidx` creates them. An index that does not fit its file
is detected and rebuilt rather than trusted.

## Keeping data current

Ensembl releases every few months, so vep-rs tracks what is installed:

- `vep-rs install --status [--check]` and `vep-rs db status [--check]` list
  installed caches and databases, and say whether a newer release exists.
- `vep-rs install --update [--remove_old]` and `vep-rs db update` fetch it.
  A database is replaced only after the new copy is complete and verified.
- Every annotation run with a cache or local database checks for a newer
  release (cached for a day) and prints the command that updates it. Set
  `VEP_RS_NO_UPDATE_CHECK=1` to turn the check off, for example on machines
  without network access.

## Usage

vep-rs accepts VEP's options under VEP's names, so existing command lines
and scripts work unchanged. A few examples:

```bash
vep-rs -i in.vcf -o out.vcf --vcf --cache --offline --fasta genome.fa \
       --sift b --polyphen b --check_existing --af_gnomade --hgvs --symbol --canonical

vep-rs -i in.vcf -o stdout --tab --cache --offline --pick --fork 8

vep-rs -i in.vcf -o out.txt --cache --offline \
       --custom file=clinvar.vcf.gz,short_name=ClinVar,format=vcf,type=exact,fields=CLNSIG \
       --plugin CADD,snv=whole_genome_SNVs.tsv.gz \
       --plugin SpliceAI,snv=spliceai_scores.raw.snv.hg38.vcf.gz,indel=spliceai_scores.raw.indel.hg38.vcf.gz

filter_vep -i out.vcf -o filtered.vcf --filter "IMPACT is HIGH and gnomADe_AF < 0.001"
```

Input formats are VCF, VEP default, region, HGVS, SPDI, variant IDs and
CAID. Output formats are default, tab, JSON and VCF, plus the stats HTML
and text. `--fork N` sets the number of worker threads (default: all CPUs).

### Plugins

`--plugin Name,args` works as in VEP, with the same arguments and output.
The plugins are compiled in, so no `--dir_plugins` is needed. They still
read the same data files (CADD, dbNSFP, SpliceAI, REVEL, AlphaMissense,
LOFTEE, UTRAnnotator, ...). Three plugins used to need programs:

- **GeneSplicer.** The GeneSplicer algorithm (MDD trees and Markov models)
  is built in. Pass the training directory as before
  (`GeneSplicer,binary=...,training=/path/to/GeneSplicer/human`). The
  binary argument is accepted and ignored.
- **LD.** The `ld_vcf` program is built in. Genotype VCF collections come
  from the bundled `vcf_config.json`, from `ENSEMBL_VARIATION_VCF_CONFIG_FILE`,
  or with `ENSEMBL_VARIATION_VCF_ROOT_DIR` for relative paths. Files may be
  local or remote (`"type": "remote"`). As in VEP, this plugin needs database
  mode.
- **Draw.** PNGs are drawn natively and are pixel-identical to the images
  Perl's GD produces.

### variant_recoder, haplo and vep_convert_cache

These take the options of their Perl namesakes and write the same output.

```bash
variant_recoder --id rs699,ENST00000366667.6:c.803T>C --species homo_sapiens --pretty
variant_recoder -i ids.txt --fields id,hgvsg,spdi,vcf_string --vcf_string --database --dir ydb

haplo -i phased.vcf.gz --cache --offline --fasta genome.fa -o haplotypes.txt
haplo -i phased.vcf.gz --cache --offline --json --haplotype_frequencies freqs.txt

vep_convert_cache --dir ~/.vep --species all --version all --sereal
```

variant_recoder runs on a server or on local database copies
(`--dir`, from `vep-rs db install`). haplo reads caches, GFF + FASTA or a
database. vep_convert_cache writes Sereal files that both vep-rs and Perl
VEP can read, and bgzip/tabix-indexed variant files.

### Remote files

`--custom` files, plugin data and bigWig files may be `http://`, `https://`
or `ftp://` URLs. They are read with HTTP range requests, and their
`.tbi`/`.csi` indexes are fetched alongside.

## Where vep-rs differs from VEP 115

vep-rs reproduces VEP's output, quirks included. It departs from VEP only
where VEP is plainly wrong, and every such case is listed here:

- **`--gff` mode quirks are opt-in.** Perl VEP drops transcripts under
  unsupported GFF feature types (such as `ncRNA_gene`), always gives GFF
  translations version 1, and reads minus-strand UTR sequence from the
  wrong interval. By default vep-rs uses the real UTR and the CDS version;
  `--gff_vep_compat` reproduces all three behaviours exactly.
- **Known variants in yeast database mode.** Perl VEP looks known variants
  up through a seq_region name hash in which the last row wins. For yeast,
  that row's id has no variants, so Perl reports none. vep-rs uses the
  core's seq_region_id and reports them.
- **RefSeqHGVS.** The copy of this plugin shipped with VEP 115 calls a
  removed API method (`hgvs_coding`), so it only prints warnings. vep-rs
  does what the plugin is meant to do: it reports HGVSc/HGVSp on the
  matching NM_ transcripts of the otherfeatures database.
- **`--minimal --hgvs` on one mixed multi-allelic record**
  (`tests/known_diffs.txt`). VEP reports a frameshift HGVSp for an SNV
  piece. vep-rs reports the missense change that VEP's own Consequence and
  Amino_acids columns show.
- **Plain-gzip FASTA.** Perl VEP crashes on it (htslib cannot index it).
  vep-rs streams it, and reads bgzipped FASTA at random as VEP does.
- **A `.gzi` that does not match its FASTA.** Ensembl release 116 publishes
  a yeast `dna_index` `.gzi` made for another compression of the `.fa.gz`
  beside it. htslib cannot read sequence through it, so Perl VEP gets `N`
  reference bases and writes wrong HGVSc (`c.3824N>G`, `c.3824insG` for an
  SNV). vep-rs checks every `.gzi` against the file's BGZF blocks and
  rebuilds it when it does not fit; `vep-rs install` repairs it on
  download.
- **variant_recoder `--var_synonyms` with VCF or ID input of structural
  variants** dies in Perl (a method called on the wrong object). vep-rs
  gives an empty synonym list.
- **haplo, missing alleles.** In a genotype such as `0|.` Perl takes the
  missing allele for an empty one and deletes the reference bases, so a
  haplotype gains a spurious deletion. vep-rs leaves that copy as
  reference.
- **haplo, variant links.** A CDS diff's `variation_feature` is found with
  the transcript's own coordinates. Perl used those of the buffer's last
  transcript, so for a variant shared by two transcripts it often found
  none and left the link out of the JSON.
- **haplo, Sereal caches.** The transcript-coordinate scan also reads
  `N-M.sereal` files; Perl's scan only looked for `N-M.gz`.

## Testing

Results of the last full run (2026-12-28, VEP 115.2 as the reference):

![Test results: 763 of 765 cases identical to VEP 115 or passing, 2 skipped, none failing](docs/tests.svg)

| suite | cases | result |
|---|---:|---|
| VEP parity matrix (`tests/matrix.txt`) | 625 | 625 identical to VEP 115 |
| &nbsp;&nbsp;of which plugins (all 85 of VEP_plugins 115) | 368 | 368 identical |
| &nbsp;&nbsp;of which human chr21 cache, GFF and HGVS/SPDI/ID input | 84 | 84 identical |
| &nbsp;&nbsp;of which `--custom` sources | 33 | 33 identical |
| &nbsp;&nbsp;of which `--database` (MySQL and local SQLite copies) | 26 | 26 identical |
| &nbsp;&nbsp;of which refseq/merged, regulatory, Sereal, SVs, flags and formats | 114 | 114 identical |
| variant_recoder (`tests/recoder.txt`) | 25 | 25 identical |
| haplo (`tests/haplo.txt`), yeast and human chr21 | 19 | 19 identical |
| filter_vep (`tests/filter_cases.txt`) | 32 | 30 identical; 2 skipped because VEP needs the Ensembl ontology server for them |
| installer, local Ensembl FTP mirror (`scripts/install_test.sh`) | 14 | 14 pass |
| installer, live Ensembl FTP, release 116 (`scripts/live_ensembl_test.sh`) | 6 | 6 pass |
| Rust unit tests (`cargo test`) | 44 | 44 pass |

The large inputs inside the matrix match VEP entry for entry: 52,000
ClinVar chr21 variants with `--everything`, 26,400 synthetic chr21
variants, and 3,241 lines of human haplo output.

How the suites work:

`tests/matrix.txt` lists 625 configurations: options, input formats, output
formats, caches, GFF, database and registry modes, `--custom` sources and
every plugin, with their error paths. Each one is run through VEP 115 and
through vep-rs, and the outputs, warnings and any files the run writes are
compared. PNGs and SQLite files are compared by content.

```bash
scripts/fetch_testdata.sh                 # Ensembl 115 chr21 GFF3/FASTA, ClinVar, synthetic sets
scripts/make_db_testdata.sh ...           # MySQL fixtures; other make_*.sh/py scripts build plugin data
VEP_PLUGINS=/path/to/VEP_plugins scripts/truth_matrix.sh /path/to/vep/env/bin   # VEP 115 truth
scripts/rs_matrix.sh                      # vep-rs
python3 scripts/matrix_compare.py .       # one line per configuration: OK or DIFF
python3 scripts/recoder_compare.py /path/to/vep/env/bin target/release/variant_recoder
python3 scripts/haplo_compare.py /path/to/vep/env/bin target/release/haplo
```

`scripts/install_test.sh target/release/vep-rs` tests the installer
against a local mirror of the Ensembl FTP layout
(`scripts/make_mirror_testdata.sh`): INSTALL.pl's options, `--status` and
`--update`, a damaged download, and annotation with the installed cache.
`scripts/live_ensembl_test.sh target/release/vep-rs [DIR] [samtools]` does
the same against the live Ensembl FTP (about 400 MB): it installs the
newest yeast cache, FASTA and databases, and requires cache and
`--database` annotation of the same variants to be identical. With
release 116 both installs take about two minutes and all checks pass.

`tests/recoder.txt` and `tests/haplo.txt` hold the variant_recoder and
haplo configurations; their compare scripts run Perl and vep-rs and
compare parsed JSON or text. `scripts/make_convert_testdata.sh` checks
vep_convert_cache: the caches it converts, with Perl and with vep-rs, are
bases of matrix configurations, so each tool's output is read by both.

Truth comes from bioconda's `ensembl-vep=115.2` with the matching
VEP_plugins checkout. `PERL_HASH_SEED=0` is set so that plugins whose
output depends on Perl's hash order give a single answer; vep-rs emulates
that order where VEP leaks it. The test data are generated by the scripts
and are not committed.

## Benchmarks

Measured on 2026-12-28 on a 4-CPU x86_64 Linux machine (Xeon at 2.3 GHz,
16 GB RAM), VEP 115.2 from Bioconda against vep-rs from this repository.
Every scenario's outputs were compared line by line.

![Run time per task, log scale](docs/runtime.svg)

![Peak memory per task: vep-rs uses 23 to 88% less, except against VEP split over four processes](docs/memory.svg)

| scenario | VEP 115 | vep-rs | speed-up | VEP peak RSS | vep-rs peak RSS | identical lines |
|---|---:|---:|---:|---:|---:|---:|
| GFF3 + FASTA, 52,000 ClinVar chr21 variants | 5 m 00 s | 5.2 s | 58x | 1356 MiB | 736 MiB | 100.000% |
| chr21 cache + FASTA, 52,000 variants, --everything | 12 m 26 s | 24.4 s | 31x | 1639 MiB | 892 MiB | 100.000% |
| as above, --fork 4 | 2 m 58 s | 25.3 s | 7x | 615 MiB | 884 MiB | 100.000% |
| chr21 cache + FASTA, 3,000 variants, --everything (start-up bound) | 49.3 s | 5.4 s | 9x | 1178 MiB | 907 MiB | 100.000% |
| chr21 cache, 26,400 synthetic variants, tab output, --hgvs --check_existing | 5 m 52 s | 14.0 s | 25x | 2173 MiB | 949 MiB | 100.000% |
| --database (local MySQL, yeast), 444 variants, --check_existing --hgvs | 3.2 s | 0.2 s | 17x | 146 MiB | 36 MiB | 100.000% |
| filter_vep on the 52,000-variant --everything VCF | 56.8 s | 7.6 s | 8x | 16 MiB | 8 MiB | 100.000% |
| variant_recoder, 1,000 yeast VCF records, all fields (local MySQL) | 28.8 s | 1.7 s | 17x | 420 MiB | 68 MiB | 100.000% |
| haplo, SGRP chr I (982 records, 39 strains), cache + FASTA | 1.2 s | 0.2 s | 5x | 104 MiB | 13 MiB | 100.000% |
| haplo, 100 chr21 records (every 30th of mixed21), 2 samples, cache + FASTA | 4 m 17 s | 1.9 s | 135x | 933 MiB | 164 MiB | 100.000% |

Notes:

- vep-rs uses every CPU by default, so `--fork 4` changes nothing for it.
  The 52,000-variant row is the fairest comparison with VEP at its best.
  There, VEP with four processes takes 3 minutes and vep-rs 25 seconds.
- Peak RSS is the largest single process. VEP's `--fork` children are
  separate processes, so its total memory with `--fork 4` is several times
  the figure shown.
- The full 500-record human haplo set (`hp_h21`, every sixth record of
  `mixed21.vcf`) takes VEP's haplo 1 h 40 min and 7 GB of memory.
  vep-rs takes 16 seconds, with the same 3,241 output lines.
- Both tools read the same uncompressed FASTA, so no index rebuild or
  download is counted. `db_yeast` and `variant_recoder` query the same
  local MySQL server.

Reproduce with `scripts/benchmark.py VEP_ENV_BIN target/release/vep-rs`;
`scripts/make_charts.py` redraws the figures from `docs/benchmarks.json`.
Times are wall-clock and include start-up and cache loading. "Identical
lines" counts output data lines present in both outputs; header lines
differ only by date and version.

## Layout

| path | what |
|---|---|
| `src/runner.rs`, `src/config.rs` | the run, option parsing (VEP's GetOptions spec) |
| `src/effects.rs`, `src/effects/` | consequence engine (VariationEffect.pm and friends) |
| `src/transcript.rs`, `src/hgvs.rs`, `src/seq.rs` | transcript model, HGVS, sequence utilities |
| `src/vcf.rs`, `src/variant.rs`, `src/dbinput.rs` | input parsers (VCF, VEP, HGVS, SPDI, IDs, CAID) |
| `src/of.rs`, `src/json.rs`, `src/stats.rs` | output formats and run statistics |
| `src/cache.rs`, `src/storable.rs`, `src/sereal.rs` | VEP cache reader (Storable and Sereal) |
| `src/dbmode.rs`, `src/dbcore.rs`, `src/sql.rs`, `src/ensdb.rs` | database mode, MySQL protocol client, local databases |
| `src/custom.rs`, `src/regfeat.rs`, `src/colocated.rs` | `--custom`, regulatory features, known variants |
| `src/plugins/` | the 85 plugins |
| `src/genesplicer.rs`, `src/vcfcoll.rs`, `src/gd.rs` | GeneSplicer, LD/ld_vcf, libgd ports |
| `src/tabix.rs`, `src/bgzf.rs`, `src/htsidx.rs`, `src/bigwig.rs`, `src/fasta.rs`, `src/http.rs` | bgzip/tabix/CSI, bigWig, FASTA readers, remote files |
| `src/filter.rs`, `src/recoder.rs`, `src/haplo.rs`, `src/convert_cache.rs` | filter_vep, variant_recoder, haplo, vep_convert_cache |
| `src/install.rs` | `vep-rs install` (INSTALL.pl) |
| `src/perlhash.rs` | Perl hash-order emulation where VEP's output leaks it |
| `src/bin/` | the `filter_vep`, `variant_recoder`, `haplo`, `vep_convert_cache` binaries |
| `scripts/` | test-data generators, parity harness, benchmark |
| `docs/` | benchmark results (`benchmarks.json`) and the README's figures |

## License

vep-rs is a port of Ensembl VEP and VEP_plugins (Apache License 2.0). The
built-in GeneSplicer follows GeneSplicer 1.0 (TIGR, Artistic License), and
the tiny font comes from libgd (X11 misc-fixed).
