//! Compare transcripts built from an Ensembl core database with the VEP
//! cache built from it: db_vs_cache CORE_SQLITE CACHE_ROOT SPECIES [CHR...]
use std::collections::BTreeMap;
use std::sync::Arc;
use vep_rs::transcript::Transcript;

fn key(t: &Transcript) -> String {
    let c = t.cache.as_ref().unwrap();
    let mut pf: Vec<String> = c.protein_features.iter().map(|p| format!("{}:{}-{}", p.label, p.start, p.end)).collect();
    pf.sort();
    format!(
        "{} v{:?} {}:{}-{}:{} {} gene={:?} v{:?} sym={:?}/{:?} canon={} ccds={:?} tsl={:?}\n exons={:?}\n coding={:?}\n tseq={:?}\n pep={:?}\n utr5={:?}\n utr3={:?}\n prot={:?} sp={:?} tr={:?} up={:?} iso={:?} pheno={}\n pf={:?}\n ct={}",
        t.id, t.version, t.chrom, t.start, t.end, t.strand, t.biotype, t.gene_id, t.gene_version, t.symbol, c.symbol_source, t.canonical, t.ccds, t.tsl,
        t.exons.iter().map(|e| (e.start, e.end, e.phase, e.id.as_deref().map(String::from))).collect::<Vec<_>>(),
        t.coding.as_ref().map(|c| (c.cdna_coding_start, c.cdna_coding_end, c.region_start, c.region_end, c.start_exon_phase, c.protein_id.clone(), c.protein_version.clone())),
        c.translateable_seq.as_ref().map(|s| format!("{}..{}", s.len(), &s[s.len().saturating_sub(12)..])), c.peptide.as_ref().map(|s| format!("{}..{}", s.len(), &s[s.len().saturating_sub(12)..])),
        c.five_prime_utr.as_ref().map(|s| s.len()), c.three_prime_utr.as_ref().map(|s| s.len()),
        c.protein, c.swissprot, c.trembl, c.uniparc, c.uniprot_isoform, c.gene_phenotype, pf, t.codon_table
    )
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let db: Arc<dyn vep_rs::sql::Db> = Arc::new(vep_rs::sql::Sqlite::open(std::path::Path::new(&a[1]), "core").unwrap());
    let core = vep_rs::dbcore::Core::open(db, None).unwrap();
    let cd = vep_rs::cache::CacheDir::open(&vep_rs::cache::CacheOpts {
        root_dir: a[2].clone(), species: a[3].clone(), cache_version: "115".into(), version_is_default: false, assembly: None, refseq: false, merged: false,
    }).unwrap();
    let chrs: Vec<String> = if a.len() > 4 { a[4..].to_vec() } else { core.names().to_vec() };
    let o = vep_rs::dbcore::LoadOpts { uniprot: true, protein: true, xref_refseq: true, domains: true, otherfeatures: false, merged: false, no_prefetch: false, raw: false };
    let (mut same, mut diff, mut only_db, mut only_cache) = (0, 0, 0, 0);
    for chr in chrs {
        let len = core.lengths()[&chr];
        let mut dbt: BTreeMap<String, Transcript> = BTreeMap::new();
        for r in 0..=(len / 50000) {
            for t in core.region_transcripts(&chr, r, 50000, &o, &|_| false).unwrap() { dbt.entry(t.id.clone()).or_insert(t); }
        }
        let mut ct: BTreeMap<String, Transcript> = BTreeMap::new();
        for r in 0..=(len / cd.region_size) {
            for t in cd.load_region(&chr, r).unwrap_or_default() { ct.entry(t.id.clone()).or_insert(t); }
        }
        for (id, t) in &dbt {
            match ct.get(id) {
                None => { only_db += 1; if only_db <= 3 { println!("ONLY DB {id}"); } }
                Some(c) => { let (x, y) = (key(t), key(c)); if x == y { same += 1 } else { diff += 1; if diff <= 6 { println!("DIFF\n DB: {x}\n CA: {y}"); } } }
            }
        }
        for id in ct.keys() { if !dbt.contains_key(id) { only_cache += 1; if only_cache <= 3 { println!("ONLY CACHE {id}"); } } }
    }
    println!("same={same} diff={diff} only_db={only_db} only_cache={only_cache}");
}
