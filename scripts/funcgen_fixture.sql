-- A synthetic regulation (funcgen) database for yeast, which Ensembl does
-- not make: two regulatory builds (one current), epigenomes with
-- activities, regulatory features of several types, and motif features on
-- both strands with binding matrices and transcription factor complexes.
-- Loaded into saccharomyces_cerevisiae_funcgen_115_4 (schema of the human
-- funcgen 115 dump) by scripts/make_funcgen_testdata.sh. Feature
-- seq_region_ids are the core's: chromosome I = 33, II = 28.

INSERT INTO meta (meta_id, species_id, meta_key, meta_value) VALUES (1, NULL, 'schema_type', 'funcgen');
INSERT INTO meta (meta_id, species_id, meta_key, meta_value) VALUES (2, NULL, 'schema_version', '115');
INSERT INTO meta (meta_id, species_id, meta_key, meta_value) VALUES (3, 1, 'species.production_name', 'saccharomyces_cerevisiae');
INSERT INTO meta (meta_id, species_id, meta_key, meta_value) VALUES (4, 1, 'assembly.default', 'R64-1-1');

INSERT INTO meta_coord (table_name, coord_system_id, max_length) VALUES ('regulatory_feature', 2, 901);
INSERT INTO meta_coord (table_name, coord_system_id, max_length) VALUES ('motif_feature', 2, 8);

INSERT INTO feature_type (feature_type_id, name, class, analysis_id, description, so_accession, so_term, production_name) VALUES (1, 'Promoter', 'Regulatory Feature', NULL, 'Predicted promoter', 'SO:0000167', 'promoter', NULL);
INSERT INTO feature_type (feature_type_id, name, class, analysis_id, description, so_accession, so_term, production_name) VALUES (2, 'Enhancer', 'Regulatory Feature', NULL, 'Predicted enhancer', 'SO:0000165', 'enhancer', NULL);
INSERT INTO feature_type (feature_type_id, name, class, analysis_id, description, so_accession, so_term, production_name) VALUES (3, 'CTCF Binding Site', 'Regulatory Feature', NULL, 'CTCF binding site', 'SO:0001974', 'CTCF_binding_site', NULL);
INSERT INTO feature_type (feature_type_id, name, class, analysis_id, description, so_accession, so_term, production_name) VALUES (4, 'Open chromatin', 'Regulatory Feature', NULL, 'Open chromatin', 'SO:0001747', 'open_chromatin_region', NULL);
INSERT INTO feature_type (feature_type_id, name, class, analysis_id, description, so_accession, so_term, production_name) VALUES (5, 'Epigenetically modified', 'Regulatory Feature', NULL, 'Epigenetically modified region', 'SO:0001720', 'epigenetically_modified_region', NULL);
INSERT INTO feature_type (feature_type_id, name, class, analysis_id, description, so_accession, so_term, production_name) VALUES (6, 'Regulatory Build', 'Regulatory Feature', NULL, 'Regulatory build', NULL, NULL, NULL);

-- build 1 is old; build 2 is current. With no regbuild.version meta key,
-- the API's version is the first build row's.
INSERT INTO regulatory_build (regulatory_build_id, name, release_version, description, version, initial_release_date, last_annotation_update, feature_type_id, analysis_id, is_current, sample_regulatory_feature_id) VALUES (1, 'Fixture build 1', 110, 'old', '1.0', '2023-01', '2023-01', 6, 1, 0, NULL);
INSERT INTO regulatory_build (regulatory_build_id, name, release_version, description, version, initial_release_date, last_annotation_update, feature_type_id, analysis_id, is_current, sample_regulatory_feature_id) VALUES (2, 'Fixture build 2', 115, 'current', '2.1', '2025-01', '2025-06', 6, 1, 1, NULL);

INSERT INTO epigenome (epigenome_id, name, short_name, description, production_name, gender, search_terms, full_name) VALUES (1, 'Fixture A', 'Fix-A', NULL, 'fix_a', 'unknown', NULL, NULL);
INSERT INTO epigenome (epigenome_id, name, short_name, description, production_name, gender, search_terms, full_name) VALUES (2, 'Fixture B', 'Fix B', NULL, 'fix_b', 'unknown', NULL, NULL);
INSERT INTO epigenome (epigenome_id, name, short_name, description, production_name, gender, search_terms, full_name) VALUES (3, 'Fixture C', 'Fix-C', NULL, 'fix_c', 'unknown', NULL, NULL);
INSERT INTO regulatory_build_epigenome (regulatory_build_epigenome_id, regulatory_build_id, epigenome_id) VALUES (1, 2, 1);
INSERT INTO regulatory_build_epigenome (regulatory_build_epigenome_id, regulatory_build_id, epigenome_id) VALUES (2, 2, 2);
INSERT INTO regulatory_build_epigenome (regulatory_build_epigenome_id, regulatory_build_id, epigenome_id) VALUES (3, 1, 3);

-- regulatory features (by start, ids ascending)
INSERT INTO regulatory_feature (regulatory_feature_id, feature_type_id, seq_region_id, seq_region_strand, seq_region_start, seq_region_end, stable_id, bound_start_length, bound_end_length, epigenome_count, regulatory_build_id) VALUES (1, 3, 33, 0, 2100, 2400, 'ENSR00000000004', 0, 0, 2, 2);
INSERT INTO regulatory_feature (regulatory_feature_id, feature_type_id, seq_region_id, seq_region_strand, seq_region_start, seq_region_end, stable_id, bound_start_length, bound_end_length, epigenome_count, regulatory_build_id) VALUES (2, 1, 33, 0, 9000, 9400, 'ENSR00000000001', 0, 0, 2, 2);
INSERT INTO regulatory_feature (regulatory_feature_id, feature_type_id, seq_region_id, seq_region_strand, seq_region_start, seq_region_end, stable_id, bound_start_length, bound_end_length, epigenome_count, regulatory_build_id) VALUES (3, 1, 33, 0, 9000, 9400, 'ENSR00000000007', 0, 0, 1, 1);
INSERT INTO regulatory_feature (regulatory_feature_id, feature_type_id, seq_region_id, seq_region_strand, seq_region_start, seq_region_end, stable_id, bound_start_length, bound_end_length, epigenome_count, regulatory_build_id) VALUES (4, 2, 33, 0, 9350, 9600, 'ENSR00000000002', 0, 0, 1, 2);
INSERT INTO regulatory_feature (regulatory_feature_id, feature_type_id, seq_region_id, seq_region_strand, seq_region_start, seq_region_end, stable_id, bound_start_length, bound_end_length, epigenome_count, regulatory_build_id) VALUES (5, 5, 33, 0, 12000, 12900, 'ENSR00000000003', 0, 0, 1, 2);
INSERT INTO regulatory_feature (regulatory_feature_id, feature_type_id, seq_region_id, seq_region_strand, seq_region_start, seq_region_end, stable_id, bound_start_length, bound_end_length, epigenome_count, regulatory_build_id) VALUES (6, 1, 33, 0, 120000, 120500, 'ENSR00000000006', 0, 0, 1, 1);
INSERT INTO regulatory_feature (regulatory_feature_id, feature_type_id, seq_region_id, seq_region_strand, seq_region_start, seq_region_end, stable_id, bound_start_length, bound_end_length, epigenome_count, regulatory_build_id) VALUES (7, 4, 28, 0, 4900, 5100, 'ENSR00000000005', 0, 0, 1, 2);

INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (1, 1, 'ACTIVE', 1);
INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (2, 1, 'NA', 2);
INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (3, 2, 'ACTIVE', 1);
INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (4, 2, 'INACTIVE', 2);
INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (5, 3, 'POISED', 3);
INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (6, 4, 'REPRESSED', 2);
INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (7, 5, 'ACTIVE', 1);
INSERT INTO regulatory_activity (regulatory_activity_id, regulatory_feature_id, activity, epigenome_id) VALUES (8, 7, 'POISED', 1);

-- binding matrices: M1 (8 positions, 2 3 5 8 informative, no C at 6),
-- M2 (6 positions)
INSERT INTO binding_matrix (binding_matrix_id, name, threshold, source, stable_id) VALUES (1, 'FIX1.H12', 0.5, 'SELEX', 'ENSPFM0001');
INSERT INTO binding_matrix (binding_matrix_id, name, threshold, source, stable_id) VALUES (2, 'FIX2.H12', 0.5, 'SELEX', 'ENSPFM0002');
INSERT INTO binding_matrix_frequencies (binding_matrix_frequencies_id, binding_matrix_id, position, nucleotide, frequency) VALUES
 (1,1,1,'A',10),(2,1,1,'C',10),(3,1,1,'G',10),(4,1,1,'T',10),
 (5,1,2,'A',97),(6,1,2,'C',1),(7,1,2,'G',1),(8,1,2,'T',1),
 (9,1,3,'A',1),(10,1,3,'C',1),(11,1,3,'G',97),(12,1,3,'T',1),
 (13,1,4,'A',30),(14,1,4,'C',30),(15,1,4,'G',20),(16,1,4,'T',20),
 (17,1,5,'A',1),(18,1,5,'C',97),(19,1,5,'G',1),(20,1,5,'T',1),
 (21,1,6,'A',50),(22,1,6,'G',50),(23,1,6,'T',0),
 (24,1,7,'A',25),(25,1,7,'C',25),(26,1,7,'G',25),(27,1,7,'T',25),
 (28,1,8,'A',1),(29,1,8,'C',1),(30,1,8,'G',1),(31,1,8,'T',97),
 (32,2,1,'A',80),(33,2,1,'C',5),(34,2,1,'G',10),(35,2,1,'T',5),
 (36,2,2,'A',90),(37,2,2,'C',2),(38,2,2,'G',3),(39,2,2,'T',5),
 (40,2,3,'A',40),(41,2,3,'C',40),(42,2,3,'G',10),(43,2,3,'T',10),
 (44,2,4,'A',3),(45,2,4,'C',94),(46,2,4,'G',1),(47,2,4,'T',2),
 (48,2,5,'A',5),(49,2,5,'C',5),(50,2,5,'G',5),(51,2,5,'T',85),
 (52,2,6,'A',20),(53,2,6,'C',30),(54,2,6,'G',20),(55,2,6,'T',30);

INSERT INTO transcription_factor_complex (transcription_factor_complex_id, production_name, display_name) VALUES (1, 'fixtf1', 'FIXTF1');
INSERT INTO transcription_factor_complex (transcription_factor_complex_id, production_name, display_name) VALUES (2, 'fixtf1_fixtf2', 'FIXTF1::FIXTF2');
INSERT INTO binding_matrix_transcription_factor_complex (binding_matrix_transcription_factor_complex_id, binding_matrix_id, transcription_factor_complex_id) VALUES (1, 1, 2);
INSERT INTO binding_matrix_transcription_factor_complex (binding_matrix_transcription_factor_complex_id, binding_matrix_id, transcription_factor_complex_id) VALUES (2, 1, 1);

-- motif features: on both strands of I in the promoter; one in a region
-- with only an old-build feature (VEP skips it); one on II
INSERT INTO motif_feature (motif_feature_id, binding_matrix_id, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, score, stable_id) VALUES (1, 1, 33, 9100, 9107, 1, 7.5, 'ENSM00000000001');
INSERT INTO motif_feature (motif_feature_id, binding_matrix_id, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, score, stable_id) VALUES (2, 1, 33, 9200, 9207, -1, 6.1, 'ENSM00000000002');
INSERT INTO motif_feature (motif_feature_id, binding_matrix_id, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, score, stable_id) VALUES (3, 2, 33, 9300, 9305, 1, 5.0, 'ENSM00000000003');
INSERT INTO motif_feature (motif_feature_id, binding_matrix_id, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, score, stable_id) VALUES (10, 1, 33, 10100, 10107, -1, 4.2, 'ENSM00000000010');
INSERT INTO motif_feature (motif_feature_id, binding_matrix_id, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, score, stable_id) VALUES (4, 1, 33, 120100, 120107, 1, 3.3, 'ENSM00000000004');
INSERT INTO motif_feature (motif_feature_id, binding_matrix_id, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, score, stable_id) VALUES (5, 2, 28, 5000, 5005, 1, 8.8, 'ENSM00000000005');
