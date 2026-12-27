//! An Ensembl core database read the way VEP's database mode reads it
//! (AnnotationSource::Database::Transcript over the Ensembl core API):
//! top-level sequences and their synonyms, sequence assembled from the
//! `dna` table through the assembly mapping, and genes with their
//! transcripts, exons, translations, attributes, cross-references and
//! protein features, turned into this crate's transcript model with the
//! fields VEP's prefetch fills in (translateable sequence and peptide with
//! sequence edits applied, UTRs, codon table, xref-derived identifiers).

use crate::cache::{CacheInfo, ProteinFeature};
use crate::sql::{Db, Val};
use crate::transcript::{Coding, Exon, Transcript};
use std::collections::HashMap;
use std::sync::{Arc, Mutex};

#[derive(Debug, Clone)]
pub struct SeqRegion {
    pub id: i64,
    pub name: String,
    pub length: i64,
    pub cs_id: i64,
}

#[derive(Debug, Clone)]
struct CoordSystem {
    id: i64,
    name: String,
    version: Option<String>,
    rank: i64,
    attrib: String,
}

pub struct Core {
    pub db: Arc<dyn Db>,
    cs: Vec<CoordSystem>,
    /// top-level sequence regions by name
    top: HashMap<String, SeqRegion>,
    top_order: Vec<String>,
    synonyms: HashMap<String, String>,
    seq_level: Option<i64>,
    attrib_codes: HashMap<i64, String>,
    analyses: HashMap<i64, String>,
    /// analysis.db by analysis_id
    analysis_dbs: HashMap<i64, Option<String>>,
    /// analyses whose logic name VEP has deleted (group_protein_features)
    cleaned: Mutex<std::collections::HashSet<i64>>,
    analysis_labels: HashMap<i64, String>,
    external_dbs: HashMap<i64, String>,
    codon_tables: HashMap<i64, u8>,
    seq: Mutex<Option<(i64, Arc<Vec<u8>>)>>,
    meta: Vec<(String, String)>,
    /// the database sequence comes from (DBAdaptor dnadb): the core's, for
    /// an otherfeatures database
    dna: Option<Arc<Core>>,
}

#[derive(Clone)]
pub struct LoadOpts {
    pub uniprot: bool,
    pub protein: bool,
    pub xref_refseq: bool,
    pub domains: bool,
    pub otherfeatures: bool,
    pub merged: bool,
    pub no_prefetch: bool,
    /// every transcript, with its stable id, as the TranscriptAdaptor
    /// gives them (no annotation source's rules)
    pub raw: bool,
}

fn s(v: &Val) -> Option<String> {
    v.text()
}

fn i(v: &Val) -> i64 {
    v.int().unwrap_or(0)
}

fn in_list(ids: &[i64]) -> String {
    let v: Vec<String> = ids.iter().map(|x| x.to_string()).collect();
    if v.is_empty() { "NULL".into() } else { v.join(",") }
}

impl Core {
    pub fn open(db: Arc<dyn Db>, dna: Option<Arc<Core>>) -> Result<Core, String> {
        let q = |sql: &str| db.query(sql, &[]);
        let cs: Vec<CoordSystem> = q("SELECT coord_system_id, name, version, `rank`, attrib FROM coord_system WHERE species_id = 1")
            .or_else(|_| q("SELECT coord_system_id, name, version, `rank`, attrib FROM coord_system"))?
            .into_iter()
            .map(|r| CoordSystem { id: i(&r[0]), name: s(&r[1]).unwrap_or_default(), version: s(&r[2]).filter(|v| !v.is_empty()), rank: i(&r[3]), attrib: s(&r[4]).unwrap_or_default() })
            .collect();
        let seq_level = cs.iter().find(|c| c.attrib.contains("sequence_level")).map(|c| c.id);
        let attrib_codes: HashMap<i64, String> =
            q("SELECT attrib_type_id, code FROM attrib_type")?.into_iter().map(|r| (i(&r[0]), s(&r[1]).unwrap_or_default())).collect();
        let toplevel_id = attrib_codes.iter().find(|(_, c)| *c == "toplevel").map(|(k, _)| *k).unwrap_or(-1);
        let codon_id = attrib_codes.iter().find(|(_, c)| *c == "codon_table").map(|(k, _)| *k).unwrap_or(-1);
        let mut top = HashMap::new();
        let mut top_rows: Vec<(i64, i64, SeqRegion)> = Vec::new();
        let cs_rank: HashMap<i64, i64> = cs.iter().map(|c| (c.id, c.rank)).collect();
        for r in q(&format!(
            "SELECT sr.seq_region_id, sr.name, sr.length, sr.coord_system_id FROM seq_region sr JOIN seq_region_attrib sa ON sa.seq_region_id = sr.seq_region_id WHERE sa.attrib_type_id = {toplevel_id}"
        ))? {
            let sr = SeqRegion { id: i(&r[0]), name: s(&r[1]).unwrap_or_default(), length: i(&r[2]), cs_id: i(&r[3]) };
            top_rows.push((cs_rank.get(&sr.cs_id).copied().unwrap_or(99), sr.id, sr));
        }
        // a name in several coordinate systems resolves to the highest rank
        top_rows.sort_by_key(|(rank, id, _)| (*rank, *id));
        let mut top_order = Vec::new();
        for (_, _, sr) in top_rows {
            if !top.contains_key(&sr.name) {
                top_order.push(sr.name.clone());
                top.insert(sr.name.clone(), sr);
            }
        }
        let mut synonyms = HashMap::new();
        let by_id: HashMap<i64, String> = top.values().map(|r| (r.id, r.name.clone())).collect();
        if let Ok(rows) = q("SELECT seq_region_id, synonym FROM seq_region_synonym") {
            for r in rows {
                if let (Some(n), Some(syn)) = (by_id.get(&i(&r[0])), s(&r[1])) {
                    synonyms.entry(syn).or_insert_with(|| n.clone());
                }
            }
        }
        let mut codon_tables = HashMap::new();
        for r in q(&format!("SELECT seq_region_id, value FROM seq_region_attrib WHERE attrib_type_id = {codon_id}"))? {
            codon_tables.insert(i(&r[0]), r[1].int().unwrap_or(1) as u8);
        }
        let arows = q("SELECT analysis_id, logic_name, db FROM analysis")?;
        let analyses = arows.iter().map(|r| (i(&r[0]), s(&r[1]).unwrap_or_default())).collect();
        let analysis_dbs = arows.iter().map(|r| (i(&r[0]), s(&r[2]))).collect();
        let analysis_labels = q("SELECT analysis_id, display_label FROM analysis_description")
            .unwrap_or_default()
            .into_iter()
            .filter_map(|r| Some((i(&r[0]), s(&r[1])?)))
            .collect();
        let external_dbs = q("SELECT external_db_id, db_name FROM external_db")?.into_iter().map(|r| (i(&r[0]), s(&r[1]).unwrap_or_default())).collect();
        let meta = q("SELECT meta_key, meta_value FROM meta ORDER BY meta_id")?.into_iter().filter_map(|r| Some((s(&r[0])?, s(&r[1])?))).collect();
        Ok(Core {
            db,
            cs,
            top,
            top_order,
            synonyms,
            seq_level,
            attrib_codes,
            analyses,
            analysis_dbs,
            cleaned: Mutex::new(Default::default()),
            analysis_labels,
            external_dbs,
            codon_tables,
            seq: Mutex::new(None),
            meta,
            dna,
        })
    }

    pub fn meta(&self, key: &str) -> Vec<&str> {
        self.meta.iter().filter(|(k, _)| k == key).map(|(_, v)| v.as_str()).collect()
    }

    /// The assembly of the default top coordinate system (VEP's
    /// get_database_assembly).
    pub fn assembly(&self) -> Option<String> {
        let mut c: Vec<&CoordSystem> = self.cs.iter().filter(|c| c.attrib.contains("default_version") && c.version.is_some()).collect();
        c.sort_by_key(|c| c.rank);
        c.first().and_then(|c| c.version.clone())
    }

    pub fn schema_version(&self) -> Option<String> {
        self.meta("schema_version").first().map(|s| s.to_string())
    }

    /// Top-level sequence names, highest coordinate system first.
    pub fn names(&self) -> &[String] {
        &self.top_order
    }

    pub fn lengths(&self) -> HashMap<String, i64> {
        self.top.values().map(|r| (r.name.clone(), r.length)).collect()
    }

    /// A top-level region by seq_region_id.
    pub fn region_by_id(&self, id: i64) -> Option<&SeqRegion> {
        self.top.values().find(|r| r.id == id)
    }

    /// A top-level region by name or synonym.
    pub fn region(&self, name: &str) -> Option<&SeqRegion> {
        self.top.get(name).or_else(|| self.synonyms.get(name).and_then(|n| self.top.get(n)))
    }

    pub fn codon_table(&self, sr: i64) -> u8 {
        self.codon_tables.get(&sr).copied().unwrap_or(1)
    }

    /// The whole sequence of a top-level region, upper-cased, from the dna
    /// table: directly at the sequence level, else through the assembly
    /// mapping to it (gaps are N).
    pub fn chrom_seq(&self, name: &str) -> Option<Arc<Vec<u8>>> {
        if let Some(d) = &self.dna {
            self.region(name)?;
            return d.chrom_seq(name);
        }
        let sr = self.region(name)?.clone();
        if let Some((id, s)) = &*self.seq.lock().unwrap() {
            if *id == sr.id {
                return Some(s.clone());
            }
        }
        let seq = Arc::new(self.fetch_seq(&sr).ok()?);
        *self.seq.lock().unwrap() = Some((sr.id, seq.clone()));
        Some(seq)
    }

    fn fetch_seq(&self, sr: &SeqRegion) -> Result<Vec<u8>, String> {
        if Some(sr.cs_id) == self.seq_level {
            let r = self.db.query("SELECT sequence FROM dna WHERE seq_region_id = ?", &[Val::Int(sr.id)])?;
            let mut v = r.first().and_then(|r| r[0].bytes()).unwrap_or_default();
            v.make_ascii_uppercase();
            return Ok(v);
        }
        let mut out = vec![b'N'; sr.length as usize];
        let rows = self.db.query(
            "SELECT a.asm_start, a.asm_end, a.cmp_seq_region_id, a.cmp_start, a.cmp_end, a.ori FROM assembly a JOIN seq_region s ON s.seq_region_id = a.cmp_seq_region_id WHERE a.asm_seq_region_id = ? AND s.coord_system_id = ?",
            &[Val::Int(sr.id), Val::Int(self.seq_level.unwrap_or(-1))],
        )?;
        // components' sequence, one query each (sequence-level regions are
        // contigs of at most a few hundred kb)
        for r in rows {
            let (as_, ae, cid, cs, ce, ori) = (i(&r[0]), i(&r[1]), i(&r[2]), i(&r[3]), i(&r[4]), i(&r[5]));
            let len = ce - cs + 1;
            let d = self.db.query("SELECT SUBSTR(sequence, ?, ?) FROM dna WHERE seq_region_id = ?", &[Val::Int(cs), Val::Int(len), Val::Int(cid)])?;
            let Some(mut piece) = d.first().and_then(|r| r[0].bytes()) else { continue };
            piece.make_ascii_uppercase();
            if ori < 0 {
                piece = piece.iter().rev().map(|&b| crate::seq::comp(b)).collect();
            }
            let n = piece.len().min((ae - as_ + 1) as usize);
            let at = (as_ - 1) as usize;
            if at + n <= out.len() {
                out[at..at + n].copy_from_slice(&piece[..n]);
            }
        }
        Ok(out)
    }

    /// Transcripts of the genes overlapping one VEP cache region of a
    /// chromosome, as VEP's database mode builds them.
    /// The length of a circular sequence region (attrib circular_seq).
    pub fn circular_length(&self, name: &str) -> Option<i64> {
        let sr = self.region(name)?.clone();
        let rows = self
            .db
            .query(
                "SELECT sa.value FROM seq_region_attrib sa JOIN attrib_type a ON a.attrib_type_id = sa.attrib_type_id WHERE sa.seq_region_id = ? AND a.code = 'circular_seq'",
                &[Val::Int(sr.id)],
            )
            .ok()?;
        rows.first().and_then(|r| s(&r[0])).filter(|v| v == "1").map(|_| sr.length)
    }

    /// Current genes overlapping a span: (stable_id, start, end, strand).
    pub fn genes_overlapping(&self, name: &str, start: i64, end: i64) -> Result<Vec<(String, i64, i64, i64)>, String> {
        let Some(sr) = self.region(name).cloned() else { return Ok(vec![]) };
        let rows = self.db.query(
            &format!(
                "SELECT stable_id, seq_region_start, seq_region_end, seq_region_strand FROM gene WHERE seq_region_id = ? AND seq_region_start <= ? AND seq_region_end >= ? AND is_current = 1{}",
                self.db.order_by("seq_region_start, gene_id")
            ),
            &[Val::Int(sr.id), Val::Int(end), Val::Int(start)],
        )?;
        Ok(rows.iter().map(|r| (s(&r[0]).unwrap_or_default(), i(&r[1]), i(&r[2]), i(&r[3]))).collect())
    }

    pub fn region_transcripts(&self, name: &str, region: i64, region_size: i64, o: &LoadOpts, pheno_genes: &dyn Fn(&str) -> bool) -> Result<Vec<Transcript>, String> {
        let Some(sr) = self.region(name).cloned() else { return Ok(vec![]) };
        let rs = (region * region_size + 1).max(1);
        let re = ((region + 1) * region_size).min(sr.length);
        if rs > re {
            return Ok(vec![]);
        }
        let genes = self.db.query(
            "SELECT gene_id, stable_id, version, display_xref_id, canonical_transcript_id FROM gene WHERE seq_region_id = ? AND seq_region_start <= ? AND seq_region_end >= ? AND is_current = 1 ORDER BY gene_id",
            &[Val::Int(sr.id), Val::Int(re), Val::Int(rs)],
        )?;
        if genes.is_empty() {
            return Ok(vec![]);
        }
        let gene_ids: Vec<i64> = genes.iter().map(|g| i(&g[0])).collect();
        let tr_rows = self.db.query(
            &format!(
                "SELECT transcript_id, gene_id, stable_id, version, biotype, seq_region_start, seq_region_end, seq_region_strand, display_xref_id, analysis_id, canonical_translation_id, source FROM transcript WHERE gene_id IN ({}) ORDER BY transcript_id",
                in_list(&gene_ids)
            ),
            &[],
        )?;
        let tr_ids: Vec<i64> = tr_rows.iter().map(|r| i(&r[0])).collect();
        let list = in_list(&tr_ids);
        // exons in transcript order
        let mut exons: HashMap<i64, Vec<(i64, Exon)>> = HashMap::new();
        for r in self.db.query(
            &format!(
                "SELECT et.transcript_id, e.exon_id, e.stable_id, e.seq_region_start, e.seq_region_end, e.phase FROM exon_transcript et JOIN exon e ON e.exon_id = et.exon_id WHERE et.transcript_id IN ({list}) ORDER BY et.transcript_id, et.`rank`"
            ),
            &[],
        )? {
            exons.entry(i(&r[0])).or_default().push((
                i(&r[1]),
                Exon { start: i(&r[3]), end: i(&r[4]), phase: i(&r[5]) as i32, cdna_start: 0, cdna_end: 0, id: s(&r[2]).map(|x| x.into_boxed_str()) },
            ));
        }
        let mut translations: HashMap<i64, Vec<Val>> = HashMap::new();
        for r in self.db.query(
            &format!("SELECT translation_id, transcript_id, stable_id, version, start_exon_id, seq_start, end_exon_id, seq_end FROM translation WHERE transcript_id IN ({list})"),
            &[],
        )? {
            translations.insert(i(&r[0]), r);
        }
        let tl_ids: Vec<i64> = translations.keys().copied().collect();
        let attribs = self.attribs("transcript", &tr_ids)?;
        let tl_attribs = self.attribs("translation", &tl_ids)?;
        let tr_xrefs = self.object_xrefs("Transcript", &tr_ids)?;
        let tl_xrefs = self.object_xrefs("Translation", &tl_ids)?;
        // display xrefs of genes and transcripts
        let dx_ids: Vec<i64> = genes.iter().map(|g| i(&g[3])).chain(tr_rows.iter().map(|r| i(&r[8]))).filter(|x| *x > 0).collect();
        let dxrefs = self.xrefs(&dx_ids)?;
        let pfs = if o.domains && !o.no_prefetch { self.protein_features(&tl_ids)? } else { HashMap::new() };
        let gene_by_id: HashMap<i64, &Vec<Val>> = genes.iter().map(|g| (i(&g[0]), g)).collect();
        let gene_xref_rows = if o.otherfeatures { self.object_xrefs("Gene", &gene_ids)? } else { HashMap::new() };
        let full = self.chrom_seq(&sr.name);
        let codon_table = self.codon_table(sr.id);
        let mut out = Vec::new();
        // transcripts grouped by gene, genes in gene_id order
        for g in &genes {
            let gid = i(&g[0]);
            let gene = gene_by_id[&gid];
            let mut gene_stable = s(&gene[1]).unwrap_or_default();
            let db_gene_stable = gene_stable.clone();
            let gene_version = s(&gene[2]);
            let canonical = gene[4].int();
            let has_pheno = pheno_genes(&gene_stable);
            // gene symbol (prefetch_gene_ids)
            let mut symbol: Option<String> = None;
            let mut symbol_source: Option<String> = None;
            let mut hgnc: Option<String> = None;
            if o.otherfeatures {
                let entries: Vec<&XrefRow> = gene_xref_rows.get(&gid).map(|v| v.iter().filter(|x| x.db == "EntrezGene").collect()).unwrap_or_default();
                if entries.len() == 1 {
                    let dx = gene[3].int().and_then(|x| dxrefs.get(&x));
                    symbol = Some(dx.map(|d| d.display.clone()).unwrap_or_else(|| entries[0].display.clone()));
                    symbol_source = Some(entries[0].db.clone());
                    gene_stable = entries[0].primary.clone();
                }
            } else if let Some(dx) = gene[3].int().and_then(|x| dxrefs.get(&x)) {
                symbol = Some(dx.display.clone());
                symbol_source = Some(dx.db.clone());
                if dx.db == "HGNC" {
                    hgnc = Some(dx.primary.clone());
                }
            } else if let Some(e) = self.object_xrefs("Gene", &[gid])?.get(&gid).and_then(|v| v.iter().find(|x| x.db == "RefSeq_gene_name").cloned()) {
                symbol = Some(e.display);
            }
            for tr in tr_rows.iter().filter(|t| i(&t[1]) == gid) {
                let tid = i(&tr[0]);
                let mut stable = s(&tr[2]).unwrap_or_default();
                if stable.is_empty() {
                    continue;
                }
                let logic = tr[9].int().and_then(|a| self.analyses.get(&a)).cloned().unwrap_or_default();
                if logic == "estgene" && !o.raw {
                    continue;
                }
                let biotype = s(&tr[4]).unwrap_or_default();
                if biotype == "artifact" && !o.raw {
                    continue;
                }
                let tattr: Vec<(String, String)> = attribs.get(&tid).cloned().unwrap_or_default();
                if tattr.iter().any(|(c, _)| c == "readthrough_tra") && !o.raw {
                    continue;
                }
                let display_xref = tr[8].int().and_then(|x| dxrefs.get(&x)).map(|d| d.display.clone());
                if o.otherfeatures && !o.raw {
                    let asm = self.assembly().unwrap_or_default();
                    let grch37 = asm.contains("GRCh37");
                    let refseq_import = regex_like_refseq_import(&logic, grch37);
                    if refseq_import {
                        continue;
                    }
                    if let Some(d) = &display_xref {
                        stable = d.clone();
                    }
                }
                let Some(ex) = exons.get(&tid) else { continue };
                let exon_ids: Vec<i64> = ex.iter().map(|(id, _)| *id).collect();
                let mut info = CacheInfo {
                    db_id: tid,
                    symbol_source: symbol_source.clone(),
                    hgnc_id: hgnc.clone(),
                    gene_phenotype: has_pheno,
                    gene_key: (gene_stable != db_gene_stable).then(|| db_gene_stable.clone()),
                    source_cache: o.merged.then(|| if o.otherfeatures { "RefSeq".to_string() } else { "Ensembl".to_string() }),
                    attribs: tattr.clone(),
                    display_xref: display_xref.clone(),
                    ..Default::default()
                };
                let txrefs = tr_xrefs.get(&tid).cloned().unwrap_or_default();
                let ccds = txrefs.iter().find(|x| x.db == "CCDS").map(|x| x.display.clone()).unwrap_or_else(|| "-".into());
                if o.xref_refseq {
                    let r: Vec<String> = txrefs.iter().filter(|x| x.db == "RefSeq_mRNA").map(|x| x.display.clone()).collect();
                    info.refseq = Some(if r.is_empty() { "-".into() } else { r.join(",") });
                }
                let tsl = tattr.iter().find(|(c, _)| c == "TSL").and_then(|(_, v)| {
                    let i = v.find("tsl")?;
                    let d: String = v[i + 3..].chars().take_while(|c| c.is_ascii_digit()).collect();
                    (!d.is_empty()).then_some(d)
                });
                let strand = i(&tr[7]);
                let mut t = Transcript {
                    id: stable.clone(),
                    version: s(&tr[3]),
                    chrom: sr.name.clone(),
                    start: i(&tr[5]),
                    end: i(&tr[6]),
                    strand,
                    biotype: biotype.clone(),
                    gene_id: Some(gene_stable.clone()),
                    gene_version: gene_version.clone(),
                    symbol: symbol.clone(),
                    canonical: canonical == Some(tid),
                    mane_select: tattr.iter().any(|(c, _)| c == "MANE_Select"),
                    mane_plus_clinical: tattr.iter().any(|(c, _)| c == "MANE_Plus_Clinical"),
                    tsl,
                    ccds: Some(ccds),
                    source: info.source_cache.clone().unwrap_or_default(),
                    exons: ex.iter().map(|(_, e)| e.clone()).collect(),
                    introns: vec![],
                    coding: None,
                    has_frameshift_intron: false,
                    codon_table,
                    first_exon_phase: -1,
                    length: 0,
                    cache: None,
                };
                t.finalise();
                // spliced sequence with _rna_edit edits applied
                let rna_edits: Vec<SeqEdit> = tattr.iter().filter(|(c, _)| c == "_rna_edit").filter_map(|(_, v)| SeqEdit::parse(v)).collect();
                let spliced = full.as_ref().map(|f| {
                    let mut s = String::with_capacity(t.length as usize);
                    for e in &t.exons {
                        let seg = crate::fasta::subseq(f, e.start, e.end);
                        s.push_str(&if strand < 0 { crate::seq::revcomp(&seg) } else { seg });
                    }
                    apply_edits(&mut s, &rna_edits);
                    s
                });
                let tl = tr[10].int().and_then(|x| translations.get(&x)).or_else(|| translations.values().find(|r| i(&r[1]) == tid));
                if let Some(tl) = tl {
                    let tl_id = i(&tl[0]);
                    let (se, ss, ee, es) = (i(&tl[4]), i(&tl[5]), i(&tl[6]), i(&tl[7]));
                    let si = exon_ids.iter().position(|&x| x == se);
                    let ei = exon_ids.iter().position(|&x| x == ee);
                    if let (Some(si), Some(ei)) = (si, ei) {
                        let mut cs = t.exons[si].cdna_start + ss - 1;
                        let mut ce = t.exons[ei].cdna_start + es - 1;
                        if !rna_edits.is_empty() {
                            match tattr.iter().find(|(c, _)| c == "_transl_start") {
                                Some((_, v)) => cs = v.trim().parse().unwrap_or(cs),
                                None => {
                                    let mut sorted = rna_edits.clone();
                                    sorted.sort_by(|a, b| b.start.cmp(&a.start));
                                    for x in &sorted {
                                        if x.start < cs {
                                            cs += x.length_diff();
                                        }
                                    }
                                }
                            }
                            match tattr.iter().find(|(c, _)| c == "_transl_end") {
                                Some((_, v)) => ce = v.trim().parse().unwrap_or(ce),
                                None => {
                                    let mut sorted = rna_edits.clone();
                                    sorted.sort_by(|a, b| b.start.cmp(&a.start));
                                    for x in &sorted {
                                        if x.start <= ce {
                                            ce += x.length_diff();
                                        }
                                    }
                                }
                            }
                        }
                        let to_genomic = |c: i64| -> Option<i64> {
                            let e = t.exons.iter().find(|e| e.cdna_start <= c && c <= e.cdna_end)?;
                            Some(if strand == 1 { e.start + (c - e.cdna_start) } else { e.end - (c - e.cdna_start) })
                        };
                        let (region_start, region_end) = match (to_genomic(cs), to_genomic(ce)) {
                            (Some(a), Some(b)) => (a.min(b), a.max(b)),
                            _ => (t.start, t.end),
                        };
                        let start_exon_phase = t.exons[si].phase;
                        let tl_stable = s(&tl[2]);
                        info.tl_stable_id = tl_stable.clone();
                        let txl = tl_xrefs.get(&tl_id).cloned().unwrap_or_default();
                        let gb: Vec<&XrefRow> = txl.iter().filter(|x| x.db == "GenBank").collect();
                        // hgvs_protein's reference name: the translation's
                        // stable id for Ensembl/LRG transcripts and those
                        // whose analysis names no db, else the one GenBank
                        // protein (or none: ".1")
                        let analysis_db = tr[9].int().and_then(|a| self.analysis_dbs.get(&a));
                        let protein_id = if stable.starts_with("ENS") || stable.starts_with("LRG") || !matches!(analysis_db, Some(Some(_))) {
                            tl_stable.clone()
                        } else if gb.len() == 1 {
                            Some(gb[0].primary.clone())
                        } else {
                            Some(String::new())
                        };
                        if o.protein {
                            info.protein = tl_stable.clone();
                            if gb.len() == 1 {
                                info.protein = Some(gb[0].primary.clone());
                            }
                        }
                        if o.uniprot {
                            let j = |db: &str| -> String {
                                let v: Vec<String> = txl.iter().filter(|x| x.db == db).map(|x| x.display.clone()).collect();
                                if v.is_empty() { "-".into() } else { v.join(",") }
                            };
                            info.swissprot = Some(j("Uniprot/SWISSPROT"));
                            info.trembl = Some(j("Uniprot/SPTREMBL"));
                            info.uniparc = Some(j("UniParc"));
                            info.uniprot_isoform = Some(j("Uniprot_isoform"));
                        }
                        t.coding = Some(Coding {
                            cdna_coding_start: cs,
                            cdna_coding_end: ce,
                            region_start,
                            region_end,
                            start_exon_phase,
                            protein_id,
                            protein_version: s(&tl[3]),
                        });
                        if let Some(sp) = &spliced {
                            if !o.no_prefetch {
                                let mut ts = crate::seq::psubstr(sp, cs - 1, Some(ce - cs + 1)).unwrap_or("").to_string();
                                if start_exon_phase > 0 {
                                    ts = format!("{}{ts}", "N".repeat(start_exon_phase as usize));
                                }
                                let mut pep = crate::seq::translate_transcript(codon_table, &ts);
                                if let Some(p) = pep.as_mut() {
                                    let mut edits: Vec<SeqEdit> = Vec::new();
                                    for code in ["initial_met", "_selenocysteine", "amino_acid_sub", "_stop_codon_rt"] {
                                        for (c, v) in tl_attribs.get(&tl_id).map(|v| v.as_slice()).unwrap_or(&[]) {
                                            if c == code {
                                                if let Some(e) = SeqEdit::parse(v) {
                                                    edits.push(e);
                                                }
                                            }
                                        }
                                    }
                                    apply_edits(p, &edits);
                                }
                                info.translateable_seq = Some(ts);
                                info.peptide = pep;
                                info.five_prime_utr = (cs > 1).then(|| sp.get(..(cs - 1) as usize).unwrap_or("").to_string()).filter(|s| !s.is_empty());
                                info.three_prime_utr = sp.get(ce as usize..).map(|s| s.to_string()).filter(|s| !s.is_empty());
                                if let Some(p) = pfs.get(&tl_id) {
                                    info.protein_features = p.clone();
                                }
                            }
                        }
                    }
                }
                if t.coding.is_none() && !o.no_prefetch {
                    info.translateable_seq = Some(String::new());
                }
                info.members = vec![
                    ("stable_id".into(), Some(t.id.clone())),
                    ("biotype".into(), Some(t.biotype.clone())),
                    ("version".into(), t.version.clone()),
                    ("start".into(), Some(t.start.to_string())),
                    ("end".into(), Some(t.end.to_string())),
                    ("strand".into(), Some(t.strand.to_string())),
                    ("dbID".into(), Some(tid.to_string())),
                    ("source".into(), s(&tr[11])),
                    ("is_canonical".into(), t.canonical.then(|| "1".to_string())),
                    ("_gene_stable_id".into(), t.gene_id.clone()),
                    ("_gene_symbol".into(), t.symbol.clone()),
                    ("_gene_symbol_source".into(), info.symbol_source.clone()),
                    ("_gene_phenotype".into(), Some(if has_pheno { "1" } else { "0" }.into())),
                    ("_ccds".into(), t.ccds.clone()),
                ];
                t.cache = Some(Arc::new(info));
                out.push(t);
            }
        }
        Ok(out)
    }

    fn attribs(&self, kind: &str, ids: &[i64]) -> Result<HashMap<i64, Vec<(String, String)>>, String> {
        let mut m: HashMap<i64, Vec<(String, String)>> = HashMap::new();
        if ids.is_empty() {
            return Ok(m);
        }
        let sql = format!("SELECT a.{kind}_id, a.attrib_type_id, a.value FROM {kind}_attrib a WHERE a.{kind}_id IN ({}){}", in_list(ids), self.db.natural_order("a"));
        for r in self.db.query(&sql, &[])? {
            let code = self.attrib_codes.get(&i(&r[1])).cloned().unwrap_or_default();
            m.entry(i(&r[0])).or_default().push((code, s(&r[2]).unwrap_or_default()));
        }
        Ok(m)
    }

    fn object_xrefs(&self, kind: &str, ids: &[i64]) -> Result<HashMap<i64, Vec<XrefRow>>, String> {
        let mut m: HashMap<i64, Vec<XrefRow>> = HashMap::new();
        let mut seen = std::collections::HashSet::new();
        if ids.is_empty() {
            return Ok(m);
        }
        for r in self.db.query(
            &format!(
                "SELECT ox.ensembl_id, x.dbprimary_acc, x.display_label, x.external_db_id, x.xref_id FROM object_xref ox JOIN xref x ON x.xref_id = ox.xref_id WHERE ox.ensembl_object_type = '{kind}' AND ox.ensembl_id IN ({}){}",
                in_list(ids),
                self.db.natural_order("ox")
            ),
            &[],
        )? {
            // an xref linked more than once is one DBEntry (DBEntryAdaptor's %seen)
            if !seen.insert((i(&r[0]), i(&r[4]))) {
                continue;
            }
            let db = self.external_dbs.get(&i(&r[3])).cloned().unwrap_or_default();
            m.entry(i(&r[0])).or_default().push(XrefRow { primary: s(&r[1]).unwrap_or_default(), display: s(&r[2]).unwrap_or_default(), db });
        }
        Ok(m)
    }

    fn xrefs(&self, ids: &[i64]) -> Result<HashMap<i64, XrefRow>, String> {
        let mut m = HashMap::new();
        if ids.is_empty() {
            return Ok(m);
        }
        for r in self.db.query(&format!("SELECT xref_id, dbprimary_acc, display_label, external_db_id FROM xref WHERE xref_id IN ({})", in_list(ids)), &[])? {
            let db = self.external_dbs.get(&i(&r[3])).cloned().unwrap_or_default();
            m.insert(i(&r[0]), XrefRow { primary: s(&r[1]).unwrap_or_default(), display: s(&r[2]).unwrap_or_default(), db });
        }
        Ok(m)
    }

    fn protein_features(&self, tl_ids: &[i64]) -> Result<HashMap<i64, Vec<ProteinFeature>>, String> {
        let mut m: HashMap<i64, Vec<ProteinFeature>> = HashMap::new();
        if tl_ids.is_empty() {
            return Ok(m);
        }
        let order = self.db.natural_order("p");
        let rows = if order.is_empty() {
            // MySQL: ProteinFeatureAdaptor's own query, one translation at a
            // time, so the server returns the rows in the order Perl sees
            // (a list of ids is answered from an index sorted by hit_name)
            let mut v = Vec::new();
            for id in tl_ids {
                // generic_fetch's statement, word for word (DBD::mysql
                // inlines the bound id)
                let rows = self.db.query(
                    &format!(
                        "SELECT  pf.protein_feature_id, pf.translation_id, pf.seq_start, pf.seq_end, pf.hit_start, pf.hit_end, pf.hit_name, pf.analysis_id, pf.score, pf.evalue, pf.perc_ident, pf.external_data, pf.hit_description, pf.cigar_line, pf.align_type, x.description, x.display_label, ip.interpro_ac \nFROM (( (protein_feature pf) \n  LEFT JOIN interpro ip ON pf.hit_name = ip.id ) \n  LEFT JOIN xref x ON x.dbprimary_acc = ip.interpro_ac ) \n WHERE pf.translation_id = {id}"
                    ),
                    &[],
                )?;
                // to the columns used below
                v.extend(rows.into_iter().map(|r| vec![r[1].clone(), r[2].clone(), r[3].clone(), r[7].clone(), r[6].clone()]));
            }
            v
        } else {
            // aln_idx order, which MySQL mostly answers these queries in
            self.db.query(&format!("SELECT p.translation_id, p.seq_start, p.seq_end, p.analysis_id, p.hit_name FROM protein_feature p WHERE p.translation_id IN ({}){}", in_list(tl_ids), self.db.order_by("p.translation_id, p.hit_name, p.seq_start, p.seq_end, p.hit_start, p.hit_end, p.analysis_id")), &[])?
        };
        // in the server's order; group_protein_features orders them when VEP
        // lazy-loads the transcript
        for r in rows {
            let dl = self.analysis_labels.get(&i(&r[3])).cloned();
            let hs = s(&r[4]);
            let mut label = [dl, hs].into_iter().flatten().filter(|s| !s.is_empty() && s != "0").collect::<Vec<_>>().join(":");
            label = label.chars().map(|c| if c.is_whitespace() || c == ';' || c == '=' { '_' } else { c }).collect();
            m.entry(i(&r[0])).or_default().push(ProteinFeature { label, start: i(&r[1]), end: i(&r[2]), analysis: i(&r[3]) });
        }
        Ok(m)
    }

    /// Translation::get_all_ProteinFeatures as VEP's prefetch sees it: the
    /// features in a hash of lists by lc(logic_name), flattened in hash
    /// order. VEP then deletes all but the display label from each
    /// feature's analysis, and the analysis adaptor shares those objects,
    /// so for every later translation an analysis seen before has no logic
    /// name and its features join the '' list.
    pub fn group_protein_features(&self, raw: &[ProteinFeature]) -> Vec<ProteinFeature> {
        let mut cleaned = self.cleaned.lock().unwrap();
        let mut h: crate::perlhash::PHash<Vec<ProteinFeature>> = crate::perlhash::PHash::new();
        for f in raw {
            let key = if cleaned.contains(&f.analysis) { String::new() } else { self.analyses.get(&f.analysis).map(|l| l.to_lowercase()).unwrap_or_default() };
            h.entry_or(&key, Vec::new).push(f.clone());
        }
        cleaned.extend(raw.iter().map(|f| f.analysis));
        h.values().flat_map(|v| v.iter().cloned()).collect()
    }
}

fn regex_like_refseq_import(logic: &str, grch37: bool) -> bool {
    if grch37 {
        logic.starts_with("refseq") && logic.ends_with("import") && logic.len() > "refseqimport".len()
    } else {
        // ^refseq_[a-z]+_import$
        logic.strip_prefix("refseq_").and_then(|r| r.strip_suffix("_import")).is_some_and(|m| !m.is_empty() && m.bytes().all(|b| b.is_ascii_lowercase()))
    }
}

#[derive(Debug, Clone)]
struct XrefRow {
    primary: String,
    display: String,
    db: String,
}

/// Bio::EnsEMBL::SeqEdit from an attribute value "start end alt_seq".
#[derive(Debug, Clone)]
pub struct SeqEdit {
    pub start: i64,
    pub end: i64,
    pub alt: String,
}

impl SeqEdit {
    pub fn parse(v: &str) -> Option<SeqEdit> {
        let mut f = v.split_whitespace();
        let start = f.next()?.parse().ok()?;
        let end = f.next()?.parse().ok()?;
        let alt = f.next().unwrap_or("").to_string();
        Some(SeqEdit { start, end, alt })
    }
    pub fn length_diff(&self) -> i64 {
        self.alt.len() as i64 - (self.end - self.start + 1)
    }
}

/// Apply edits from the highest start down, as Ensembl does.
fn apply_edits(s: &mut String, edits: &[SeqEdit]) {
    let mut e = edits.to_vec();
    e.sort_by(|a, b| b.start.cmp(&a.start));
    for x in e {
        let len = (x.end - x.start + 1).max(0);
        if let Some(r) = crate::seq::psubstr_replace(s, x.start - 1, len, &x.alt) {
            *s = r;
        }
    }
}

/// DBEntryAdaptor::_type_by_external_id: how a name is compared.
fn extid_cmp(name: &str) -> Option<(&'static str, String)> {
    if name.contains(['_', '%', '[']) {
        let b = name.as_bytes();
        if b.first() == Some(&b'%') || (b.len() > 1 && b[1] == b'%') {
            // "too vague"
            return None;
        }
        let mut n = name.to_string();
        if b.len() > 2 && b[2] == b'_' && b[0].is_ascii_alphanumeric() && b[1].is_ascii_alphanumeric() {
            n.insert(2, '\\');
        }
        Some(("LIKE", n))
    } else {
        Some(("=", name.to_string()))
    }
}

impl Core {
    /// TranscriptAdaptor::fetch_by_stable_id (with its stable_id.version
    /// fallback): a transcript_id.
    pub fn transcript_id_by_stable_id(&self, id: &str) -> Result<Option<i64>, String> {
        let r = self.db.query("SELECT transcript_id FROM transcript WHERE stable_id = ? AND is_current = 1", &[Val::Text(id.into())])?;
        if let Some(r) = r.first() {
            return Ok(r[0].int());
        }
        if let Some((s, v)) = id.rsplit_once('.') {
            if !v.is_empty() && v.bytes().all(|b| b.is_ascii_digit()) {
                let r = self.db.query(
                    "SELECT transcript_id FROM transcript WHERE stable_id = ? AND version = ? AND is_current = 1",
                    &[Val::Text(s.into()), Val::Int(v.parse().unwrap_or(0))],
                )?;
                return Ok(r.first().and_then(|r| r[0].int()));
            }
        }
        Ok(None)
    }

    /// TranscriptAdaptor::fetch_by_translation_stable_id
    pub fn transcript_id_by_translation_stable_id(&self, id: &str) -> Result<Option<i64>, String> {
        let q = "SELECT t.transcript_id FROM translation tl, transcript t WHERE tl.stable_id = ? AND tl.transcript_id = t.transcript_id AND t.is_current = 1";
        let r = self.db.query(q, &[Val::Text(id.into())])?;
        if let Some(r) = r.first() {
            return Ok(r[0].int());
        }
        if let Some((s, v)) = id.rsplit_once('.') {
            if !v.is_empty() && v.bytes().all(|b| b.is_ascii_digit()) {
                let r = self.db.query(&format!("{q} AND tl.version = ?"), &[Val::Text(s.into()), Val::Int(v.parse().unwrap_or(0))])?;
                return Ok(r.first().and_then(|r| r[0].int()));
            }
        }
        Ok(None)
    }

    /// DBEntryAdaptor::_type_by_external_id: ids of `extra` (transcript or
    /// gene; None: the object itself) whose `ens_type` object has an xref
    /// with that accession, label or synonym.
    fn type_by_external_id(&self, name: &str, ens_type: &str, extra: Option<&str>, db_name: Option<&str>) -> Result<Vec<i64>, String> {
        let Some((op, pat)) = extid_cmp(name) else { return Ok(vec![]) };
        let (from, wher, id_sql);
        match (ens_type, extra) {
            ("Translation", Some(x)) => {
                from = "transcript t, translation tl, ".to_string();
                wher = "t.transcript_id = tl.transcript_id AND tl.translation_id = oxr.ensembl_id AND t.is_current = 1 AND ".to_string();
                id_sql = format!("t.{x}_id");
            }
            ("Transcript", Some(x)) => {
                from = "transcript t, ".to_string();
                wher = "t.transcript_id = oxr.ensembl_id AND t.is_current = 1 AND ".to_string();
                id_sql = format!("t.{x}_id");
            }
            ("Gene", _) => {
                from = "gene g, ".to_string();
                wher = "g.gene_id = oxr.ensembl_id AND g.is_current = 1 AND ".to_string();
                id_sql = "oxr.ensembl_id".to_string();
            }
            ("Transcript", None) => {
                from = "transcript t, ".to_string();
                wher = "t.transcript_id = oxr.ensembl_id AND t.is_current = 1 AND ".to_string();
                id_sql = "oxr.ensembl_id".to_string();
            }
            _ => {
                from = "translation tl, transcript t, ".to_string();
                wher = "t.transcript_id = tl.transcript_id AND tl.translation_id = oxr.ensembl_id AND t.is_current = 1 AND ".to_string();
                id_sql = "oxr.ensembl_id".to_string();
            }
        }
        // xdb.db_name LIKE 'name%': checked here, as a join on it makes
        // SQLite scan the xrefs of the database
        let db_ok = |id: Option<i64>| match db_name {
            None => true,
            Some(d) => id.and_then(|i| self.external_dbs.get(&i)).is_some_and(|n| n.to_ascii_lowercase().starts_with(&d.to_ascii_lowercase())),
        };
        let cmp = if op == "LIKE" { "LIKE ? ESCAPE '|'" } else { "= ?" };
        // LIKE's escape: a character neither engine treats specially
        let pat = if op == "LIKE" { pat.replace('|', "||").replace('\\', "|") } else { pat };
        let queries = [
            format!("SELECT {id_sql}, x.external_db_id FROM {from}xref x, object_xref oxr WHERE {wher}x.dbprimary_acc {cmp} AND x.xref_id = oxr.xref_id AND oxr.ensembl_object_type = ?"),
            format!("SELECT {id_sql}, x.external_db_id FROM {from}xref x, object_xref oxr WHERE {wher}x.display_label {cmp} AND x.xref_id = oxr.xref_id AND oxr.ensembl_object_type = ?"),
            format!("SELECT {id_sql}, x.external_db_id FROM {from}external_synonym syn, object_xref oxr, xref x WHERE {wher}syn.synonym {cmp} AND syn.xref_id = oxr.xref_id AND oxr.ensembl_object_type = ? AND x.xref_id = oxr.xref_id"),
        ];
        let mut out = std::collections::BTreeSet::new();
        for q in queries {
            for r in self.db.query(&q, &[Val::Text(pat.clone()), Val::Text(ens_type.into())])? {
                if let Some(id) = r[0].int().filter(|_| db_ok(r[1].int())) {
                    out.insert(id);
                }
            }
        }
        Ok(out.into_iter().collect())
    }

    /// TranscriptAdaptor::fetch_all_by_external_name: transcript_ids.
    pub fn transcript_ids_by_external_name(&self, name: &str, db_name: Option<&str>) -> Result<Vec<i64>, String> {
        let mut v = self.type_by_external_id(name, "Translation", Some("transcript"), db_name)?;
        v.extend(self.type_by_external_id(name, "Transcript", None, db_name)?);
        v.sort_unstable();
        v.dedup();
        Ok(v)
    }

    /// VariationFeatureAdaptor::_get_gene_transcripts: the transcripts
    /// (transcript_ids) of the gene whose name is `name`.
    pub fn gene_transcript_ids(&self, name: &str) -> Result<Vec<i64>, String> {
        let mut genes = self.type_by_external_id(name, "Translation", Some("gene"), None)?;
        genes.extend(self.type_by_external_id(name, "Transcript", Some("gene"), None)?);
        genes.extend(self.type_by_external_id(name, "Gene", None, None)?);
        genes.sort_unstable();
        genes.dedup();
        for g in genes {
            let r = self.db.query("SELECT x.display_label FROM gene g JOIN xref x ON x.xref_id = g.display_xref_id WHERE g.gene_id = ?", &[Val::Int(g)])?;
            if r.first().and_then(|r| r[0].text()).as_deref() == Some(name) {
                let t = self.db.query(
                    &format!("SELECT t.transcript_id FROM transcript t WHERE t.gene_id = ? AND t.is_current = 1{}", self.db.order_by("t.transcript_id")),
                    &[Val::Int(g)],
                )?;
                return Ok(t.iter().filter_map(|r| r[0].int()).collect());
            }
        }
        Ok(vec![])
    }

    /// Where a transcript is: its region name and start.
    pub fn transcript_location(&self, id: i64) -> Result<Option<(String, i64)>, String> {
        let r = self.db.query("SELECT seq_region_id, seq_region_start FROM transcript WHERE transcript_id = ?", &[Val::Int(id)])?;
        let Some(r) = r.first() else { return Ok(None) };
        Ok(self.region_by_id(i(&r[0])).map(|sr| (sr.name.clone(), i(&r[1]))))
    }
}

impl Core {
    /// Slice::get_all_synonyms('RefSeq_genomic'): the first one's name.
    pub fn refseq_genomic_name(&self, name: &str) -> Result<Option<String>, String> {
        let Some(sr) = self.region(name) else { return Ok(None) };
        let r = self.db.query(
            &format!(
                "SELECT s.synonym FROM seq_region_synonym s JOIN external_db e ON e.external_db_id = s.external_db_id WHERE s.seq_region_id = ? AND e.db_name = 'RefSeq_genomic'{}",
                self.db.natural_order("s")
            ),
            &[Val::Int(sr.id)],
        )?;
        Ok(r.first().and_then(|r| r[0].text()))
    }
}

impl Core {
    /// TranscriptAdaptor::fetch_all_by_biotype('protein_coding'): the
    /// (seq_region name, start, end) of every such transcript.
    pub fn protein_coding_spans(&self) -> Result<Vec<(String, i64, i64)>, String> {
        let rows = self.db.query(
            "SELECT seq_region_id, seq_region_start, seq_region_end FROM transcript WHERE biotype = 'protein_coding' AND is_current = 1",
            &[],
        )?;
        Ok(rows
            .iter()
            .filter_map(|r| {
                let sr = self.region_by_id(i(&r[0]))?;
                Some((sr.name.clone(), i(&r[1]), i(&r[2])))
            })
            .collect())
    }
}
