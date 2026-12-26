-- Synthetic rows for the yeast variation database, which has no ClinVar,
-- phenotype, synonym, CAid or structural variant data: applied to the
-- MySQL test server and to the local SQLite copy alike (make_db_testdata.sh).
-- Ids start at 90001 (9000001 for variation_feature, whose ids pass 90001)
-- so the rows are easy to spot; the deletes make the script rerunnable.
DELETE FROM source WHERE source_id >= 90001;
DELETE FROM phenotype WHERE phenotype_id >= 90001;
DELETE FROM phenotype_feature WHERE phenotype_feature_id >= 90001;
DELETE FROM phenotype_feature_attrib WHERE phenotype_feature_id >= 90001;
DELETE FROM variation_synonym WHERE variation_synonym_id >= 90001;
DELETE FROM variation_feature WHERE variation_feature_id >= 9000001;
DELETE FROM allele_synonym WHERE allele_synonym_id >= 90001;
DELETE FROM structural_variation WHERE structural_variation_id >= 90001;
DELETE FROM structural_variation_feature WHERE structural_variation_feature_id >= 90001;
DELETE FROM failed_structural_variation WHERE failed_structural_variation_id >= 90001;
-- the coordinate systems of the feature tables, which the API reads
-- before it queries one (real databases have these rows)
DELETE FROM meta_coord WHERE table_name IN ('structural_variation_feature', 'phenotype_feature');
INSERT INTO meta_coord (table_name, coord_system_id, max_length) VALUES ('structural_variation_feature', 2, 10601);
INSERT INTO meta_coord (table_name, coord_system_id, max_length) VALUES ('phenotype_feature', 2, 1782);

-- ClinVar and a structural variant source
INSERT INTO source (source_id, name, version, description, url, type, somatic_status, data_types)
  VALUES (90001, 'ClinVar', 202501, 'Fixture ClinVar', NULL, NULL, 'mixed', 'phenotype_feature');
INSERT INTO source (source_id, name, version, description, url, type, somatic_status, data_types)
  VALUES (90002, 'DGVa', 202501, 'Fixture DGVa', NULL, NULL, 'germline', 'structural_variation');

-- clinical significance of two known variants
UPDATE variation SET clinical_significance = 'pathogenic' WHERE variation_id = 305;
UPDATE variation_feature SET clinical_significance = 'pathogenic' WHERE variation_feature_id = 305;
UPDATE variation SET clinical_significance = 'likely benign,uncertain significance' WHERE variation_id = 673;
UPDATE variation_feature SET clinical_significance = 'likely benign,uncertain significance' WHERE variation_feature_id = 673;

-- phenotypes: a trait and a tumour
INSERT INTO phenotype (phenotype_id, stable_id, name, description, class_attrib_id) VALUES (90001, NULL, 'FIXA', 'Fixture disorder A', 665);
INSERT INTO phenotype (phenotype_id, stable_id, name, description, class_attrib_id) VALUES (90002, NULL, 'FIXB', 'Fixture tumour B', 664);

-- ClinVar alleles (germline: risk allele and significance)
INSERT INTO phenotype_feature (phenotype_feature_id, phenotype_id, source_id, study_id, type, object_id, is_significant, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, DNA_type)
  VALUES (90001, 90001, 90001, NULL, 'Variation', 's01-2283', 1, 33, 2283, 2283, 1, 'Germline');
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90001, 483, 'C');
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90001, 480, 'pathogenic');
INSERT INTO phenotype_feature (phenotype_feature_id, phenotype_id, source_id, study_id, type, object_id, is_significant, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, DNA_type)
  VALUES (90002, 90001, 90001, NULL, 'Variation', 's01-10109', 1, 33, 10108, 10108, 1, NULL);
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90002, 483, 'T');
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90002, 480, 'likely benign');
-- a second ClinVar record for the same allele
INSERT INTO phenotype_feature (phenotype_feature_id, phenotype_id, source_id, study_id, type, object_id, is_significant, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, DNA_type)
  VALUES (90003, 90002, 90001, NULL, 'Variation', 's01-10109', 1, 33, 10108, 10108, 1, 'Germline');
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90003, 483, 'T');
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90003, 480, 'uncertain significance');
-- somatic clinical impact
INSERT INTO phenotype_feature (phenotype_feature_id, phenotype_id, source_id, study_id, type, object_id, is_significant, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, DNA_type)
  VALUES (90004, 90002, 90001, NULL, 'Variation', 's01-12504', 1, 33, 12503, 12503, 1, 'Somatic');
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90004, 577, 'tier I - strong');
INSERT INTO phenotype_feature_attrib (phenotype_feature_id, attrib_type_id, value) VALUES (90004, 578, 'oncogenic');

-- gene phenotypes: one significant, one not
INSERT INTO phenotype_feature (phenotype_feature_id, phenotype_id, source_id, study_id, type, object_id, is_significant, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, DNA_type)
  VALUES (90005, 90001, 90001, NULL, 'Gene', 'YAL066W', 1, 33, 10091, 10399, 1, NULL);
INSERT INTO phenotype_feature (phenotype_feature_id, phenotype_id, source_id, study_id, type, object_id, is_significant, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, DNA_type)
  VALUES (90006, 90002, 90001, NULL, 'Gene', 'YAL067C', 0, 33, 7235, 9016, -1, NULL);

-- a variant synonym and a second mapping (on II: seq_region 28) of a known variant
INSERT INTO variation_synonym (variation_synonym_id, variation_id, subsnp_id, source_id, name) VALUES (90001, 819, NULL, 1, 'fixture_syn_819');
INSERT INTO variation_feature (variation_feature_id, seq_region_id, seq_region_start, seq_region_end, seq_region_strand, variation_id, allele_string, ancestral_allele, variation_name, map_weight, flags, source_id, consequence_types, variation_set_id, class_attrib_id, somatic, minor_allele, minor_allele_freq, minor_allele_count, alignment_quality, evidence_attribs, clinical_significance, display)
  VALUES (9000001, 28, 5000, 5000, 1, 819, 'T/C', NULL, 's01-12763', 2, NULL, 1, 'intergenic_variant', '', 2, 0, NULL, NULL, NULL, NULL, NULL, NULL, 1);

-- CAids: one per allele, one whose HGVS matches no allele
INSERT INTO allele_synonym (allele_synonym_id, variation_id, hgvs_genomic, name) VALUES (90001, 771, 'I:g.12503C>T', 'CA90000001');
INSERT INTO allele_synonym (allele_synonym_id, variation_id, hgvs_genomic, name) VALUES (90002, 819, 'I:g.12762T>G', 'CA90000002');
INSERT INTO allele_synonym (allele_synonym_id, variation_id, hgvs_genomic, name) VALUES (90003, 305, 'I:g.2283G>C', 'CA90000003');
INSERT INTO allele_synonym (allele_synonym_id, variation_id, hgvs_genomic, name) VALUES (90004, 819, 'I:g.12762T>C', 'CA90000004');

-- structural variants: a CNV, a deletion with inner/outer bounds, a
-- supporting record (is_evidence), a failed one and a somatic one
INSERT INTO structural_variation (structural_variation_id, variation_name, alias, source_id, study_id, class_attrib_id, clinical_significance, validation_status, is_evidence, somatic, copy_number)
  VALUES (90001, 'fsv1', NULL, 90002, NULL, 7, NULL, NULL, 0, 0, NULL);
INSERT INTO structural_variation (structural_variation_id, variation_name, alias, source_id, study_id, class_attrib_id, clinical_significance, validation_status, is_evidence, somatic, copy_number)
  VALUES (90002, 'fsv2', NULL, 90002, NULL, 12, NULL, NULL, 0, 0, NULL);
INSERT INTO structural_variation (structural_variation_id, variation_name, alias, source_id, study_id, class_attrib_id, clinical_significance, validation_status, is_evidence, somatic, copy_number)
  VALUES (90003, 'fssv3', NULL, 90002, NULL, 12, NULL, NULL, 1, 0, NULL);
INSERT INTO structural_variation (structural_variation_id, variation_name, alias, source_id, study_id, class_attrib_id, clinical_significance, validation_status, is_evidence, somatic, copy_number)
  VALUES (90004, 'fsv4_failed', NULL, 90002, NULL, 12, NULL, NULL, 0, 0, NULL);
INSERT INTO structural_variation (structural_variation_id, variation_name, alias, source_id, study_id, class_attrib_id, clinical_significance, validation_status, is_evidence, somatic, copy_number)
  VALUES (90005, 'fsv5_somatic', NULL, 90002, NULL, 10, NULL, NULL, 0, 1, NULL);
INSERT INTO failed_structural_variation (failed_structural_variation_id, structural_variation_id, failed_description_id) VALUES (90001, 90004, 1);
INSERT INTO structural_variation_feature (structural_variation_feature_id, seq_region_id, outer_start, seq_region_start, inner_start, inner_end, seq_region_end, outer_end, seq_region_strand, structural_variation_id, variation_name, source_id, study_id, class_attrib_id, allele_string, is_evidence, somatic, breakpoint_order, length, variation_set_id, allele_freq, allele_count)
  VALUES (90001, 33, NULL, 2000, NULL, NULL, 12600, NULL, 1, 90001, 'fsv1', 90002, NULL, 7, NULL, 0, 0, NULL, 10601, '', NULL, NULL);
INSERT INTO structural_variation_feature (structural_variation_feature_id, seq_region_id, outer_start, seq_region_start, inner_start, inner_end, seq_region_end, outer_end, seq_region_strand, structural_variation_id, variation_name, source_id, study_id, class_attrib_id, allele_string, is_evidence, somatic, breakpoint_order, length, variation_set_id, allele_freq, allele_count)
  VALUES (90002, 33, 9990, 10000, 10010, 10200, 10210, 10220, 1, 90002, 'fsv2', 90002, NULL, 12, NULL, 0, 0, NULL, 211, '', NULL, NULL);
INSERT INTO structural_variation_feature (structural_variation_feature_id, seq_region_id, outer_start, seq_region_start, inner_start, inner_end, seq_region_end, outer_end, seq_region_strand, structural_variation_id, variation_name, source_id, study_id, class_attrib_id, allele_string, is_evidence, somatic, breakpoint_order, length, variation_set_id, allele_freq, allele_count)
  VALUES (90003, 33, NULL, 2200, NULL, NULL, 2300, NULL, 1, 90003, 'fssv3', 90002, NULL, 12, NULL, 1, 0, NULL, 101, '', NULL, NULL);
INSERT INTO structural_variation_feature (structural_variation_feature_id, seq_region_id, outer_start, seq_region_start, inner_start, inner_end, seq_region_end, outer_end, seq_region_strand, structural_variation_id, variation_name, source_id, study_id, class_attrib_id, allele_string, is_evidence, somatic, breakpoint_order, length, variation_set_id, allele_freq, allele_count)
  VALUES (90004, 33, NULL, 2200, NULL, NULL, 2300, NULL, 1, 90004, 'fsv4_failed', 90002, NULL, 12, NULL, 0, 0, NULL, 101, '', NULL, NULL);
INSERT INTO structural_variation_feature (structural_variation_feature_id, seq_region_id, outer_start, seq_region_start, inner_start, inner_end, seq_region_end, outer_end, seq_region_strand, structural_variation_id, variation_name, source_id, study_id, class_attrib_id, allele_string, is_evidence, somatic, breakpoint_order, length, variation_set_id, allele_freq, allele_count)
  VALUES (90005, 33, NULL, 2200, NULL, NULL, 2300, NULL, 1, 90005, 'fsv5_somatic', 90002, NULL, 10, NULL, 0, 1, NULL, 101, '', NULL, NULL);
