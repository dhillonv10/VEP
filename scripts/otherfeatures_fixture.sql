-- A synthetic otherfeatures (RefSeq) database for yeast, which Ensembl does
-- not make, for --refseq and --merged in database mode. Applied by
-- scripts/make_otherfeatures_testdata.sh to a full copy of
-- saccharomyces_cerevisiae_core_115_4 named
-- saccharomyces_cerevisiae_otherfeatures_115_4. It keeps the genes of
-- chromosome I up to 60 kb and two of II and makes them RefSeq-like:
-- refseq_import analysis, RefSeq accessions as transcript display xrefs,
-- EntrezGene gene xrefs, NP_ translations, and one transcript for each of
-- the rules VEP skips or treats specially.

-- genes kept
DELETE FROM gene WHERE NOT ((seq_region_id = 33 AND seq_region_start < 60000) OR gene_id IN (32805, 31679));
DELETE FROM transcript WHERE gene_id NOT IN (SELECT gene_id FROM gene);
DELETE FROM translation WHERE transcript_id NOT IN (SELECT transcript_id FROM transcript);
DELETE FROM exon_transcript WHERE transcript_id NOT IN (SELECT transcript_id FROM transcript);
DELETE FROM exon WHERE exon_id NOT IN (SELECT exon_id FROM exon_transcript);
DELETE FROM protein_feature WHERE translation_id NOT IN (SELECT translation_id FROM translation);
-- otherfeatures databases hold no sequence: it comes from the core (dnadb)
DELETE FROM dna;

INSERT INTO analysis (analysis_id, created, logic_name, db, db_version, db_file) VALUES
 (60001, '2025-03-01 00:00:00', 'refseq_import', 'RefSeq', 'GCF_000146045.2', 'GCF_000146045.2_R64_genomic.gff'),
 (60002, '2025-03-01 00:00:00', 'refseq_yeast_import', 'RefSeq', NULL, NULL),
 (60003, '2025-03-01 00:00:00', 'estgene', NULL, NULL, NULL);
UPDATE gene SET analysis_id = 60001, display_xref_id = NULL;
UPDATE transcript SET analysis_id = 60001, stable_id = CONCAT('rna-', stable_id);

-- RefSeq accessions as transcript display xrefs (NM_ on I, XM_ on II);
-- one transcript (gene YAL066W) has none and keeps its stable_id
INSERT INTO xref (xref_id, external_db_id, dbprimary_acc, display_label, version, info_type)
 SELECT 9000000 + t.transcript_id, 1801,
        CONCAT(IF(t.seq_region_id = 33, 'NM_', 'XM_'), LPAD(t.transcript_id, 9, '0')),
        CONCAT(IF(t.seq_region_id = 33, 'NM_', 'XM_'), LPAD(t.transcript_id, 9, '0'), '.1'), '1', 'DIRECT'
 FROM transcript t WHERE t.gene_id <> 31557;
UPDATE transcript SET display_xref_id = 9000000 + transcript_id WHERE gene_id <> 31557;
UPDATE transcript SET display_xref_id = NULL WHERE gene_id = 31557;
UPDATE translation SET stable_id = CONCAT('NP_', LPAD(translation_id, 9, '0')), version = 1;

-- EntrezGene xrefs of genes: one entry for most; two for YAL068C (no gene
-- id or symbol from them); none for YAL067C; YAL063C's symbol comes from
-- its display xref instead of the entry
INSERT INTO xref (xref_id, external_db_id, dbprimary_acc, display_label, version, info_type)
 SELECT 9100000 + g.gene_id, 1300, CONCAT('85', g.gene_id), CONCAT('SYM_', g.stable_id), '0', 'DEPENDENT'
 FROM gene g WHERE g.gene_id <> 32108;
INSERT INTO object_xref (object_xref_id, ensembl_id, ensembl_object_type, xref_id, linkage_annotation, analysis_id)
 SELECT 9100000 + g.gene_id, g.gene_id, 'Gene', 9100000 + g.gene_id, NULL, 60001
 FROM gene g WHERE g.gene_id <> 32108;
INSERT INTO xref (xref_id, external_db_id, dbprimary_acc, display_label, version, info_type) VALUES
 (9200001, 1300, '9934694', 'SYM_YAL068C_B', '0', 'DEPENDENT'),
 (9200002, 50690, 'GENE63', 'GENE63', '0', 'DIRECT');
INSERT INTO object_xref (object_xref_id, ensembl_id, ensembl_object_type, xref_id, linkage_annotation, analysis_id) VALUES
 (9200001, 34694, 'Gene', 9200001, NULL, 60001);
UPDATE gene SET display_xref_id = 9200002 WHERE gene_id = 30495;

-- what VEP skips: a refseq_[a-z]+_import duplicate (YAL064C-A), an
-- estgene transcript (YAL064W), an artifact (YAL063C-A), a readthrough
-- transcript (YAL064W-B)
UPDATE transcript SET analysis_id = 60002 WHERE gene_id = 35329;
UPDATE transcript SET analysis_id = 60003 WHERE gene_id = 31785;
UPDATE transcript SET biotype = 'artifact' WHERE gene_id = 29462;
INSERT INTO transcript_attrib (transcript_id, attrib_type_id, value)
 SELECT transcript_id, 218, 'readthrough' FROM transcript WHERE gene_id = 29140;

-- RefSeqHGVS: NM_ accessions as the stable ids of every third transcript of
-- chromosome I, as in human otherfeatures databases; that of YAL060W with a
-- coding sequence three bases short of the core's, so not mappable
UPDATE transcript t JOIN xref x ON x.xref_id = t.display_xref_id
 SET t.stable_id = x.display_label WHERE t.seq_region_id = 33 AND MOD(t.transcript_id, 3) = 0;
UPDATE translation SET seq_end = seq_end - 3 WHERE transcript_id = 30333;
