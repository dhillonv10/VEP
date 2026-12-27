//! Print the translations of a VEP cache chromosome, one per line:
//! protein_id transcript_id chr coding_start coding_end strand peptide_length gene symbol
//! Usage: cache_translations CACHE_ROOT SPECIES VERSION CHR
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let cd = vep_rs::cache::CacheDir::open(&vep_rs::cache::CacheOpts {
        root_dir: a[1].clone(),
        species: a[2].clone(),
        cache_version: a[3].clone(),
        version_is_default: false,
        assembly: None,
        refseq: false,
        merged: false,
    })
    .expect("cache");
    let chr = &a[4];
    let mut seen = std::collections::HashSet::new();
    for r in 0..1000 {
        for t in cd.load_region(chr, r).expect("region") {
            let Some(c) = &t.coding else { continue };
            let Some(p) = &c.protein_id else { continue };
            if !seen.insert(p.clone()) {
                continue;
            }
            let pep = t.cache.as_ref().and_then(|x| x.peptide.clone()).unwrap_or_default();
            println!(
                "{p}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                t.id,
                t.chrom,
                c.region_start,
                c.region_end,
                t.strand,
                pep.len(),
                t.gene_id.clone().unwrap_or_default(),
                t.symbol.clone().unwrap_or_default()
            );
        }
    }
}
