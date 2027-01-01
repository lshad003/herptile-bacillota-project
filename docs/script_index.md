# Script index

Scripts in `scripts/` and `jobs/` share one numbered series. The number identifies a script; it is not a run order. Numbers 04 and 112 are not used.

## Step 1. Catalog construction and quality assessment

MAGs are dereplicated into SGBs. Representatives are screened for chimerism and for rRNA and tRNA genes, and GTDB references go through the same parsing.

| File | Purpose |
|---|---|
| `jobs/01_dereplicate_mags.sh` | Dereplication at 95% ANI |
| `scripts/02_build_sgb_manifest.py` | SGB manifest from the dereplication tables |
| `jobs/03_rrna_trna_catalog.sh` | barrnap and tRNAscan-SE, catalog set |
| `jobs/05_rrna_trna_references.sh` | barrnap and tRNAscan-SE, reference set |
| `scripts/06_parse_rrna_trna.py` | Feature parsing, both sets |
| `jobs/07_gunc_screen_representatives.sh` | Chimerism screening |
| `scripts/08_stage_gunc_input.py` | Protein calls for the above |
| `scripts/09_audit_gunc.py` | Chimerism summary |
| `scripts/10_figure1_catalog.py` | Figure 1 |
| `scripts/11_make_step1_tables.py` | Supplementary tables S1 to S3 |
| `scripts/87_figure_feature_length_ratio.py` | Figure 4, feature recovery against feature length |

## Step 2. Novelty against GTDB r220

Wild representatives are classified against GTDB r220, and counts per genus are compared with GTDB species clusters. Ruminococcaceae representatives are also dereplicated together with four other genome sets.

| File | Purpose |
|---|---|
| `scripts/12_stage_wild_sgb_batchfile.py` | GTDB-Tk batch file for the wild representatives |
| `jobs/13_gtdbtk_wild_sgb.sh` | Classification against GTDB r220 |
| `scripts/14_verify_wild_classify.py` | Assignments compared against the SGB manifest |
| `scripts/15_audit_wild_classify_flags.py` | GTDB-Tk quality flags against contamination and GUNC |
| `scripts/16_novelty_proportions.py` | Novelty proportions and per-genus expansion |
| `scripts/17_sampling_effort_all_genera.py` | Expansion against GTDB species-cluster counts |
| `scripts/18_genus_r220_to_r226_map.py` | Genus stability from r220 to r226 |
| `scripts/19_stage_rum_drep.py` | Dereplication input, first set |
| `scripts/20_stage_gtdb_refs_rum.py` | Dereplication input set, GTDB references |
| `scripts/21_stage_amph_into_drep.py` | Dereplication input, amphibian sets |
| `jobs/22_pooled_drep_rum.sh` | Joint dereplication of five sets at 95% ANI |
| `scripts/23_pooled_drep_multiarm_audit.py` | Cluster composition by set |
| `scripts/24_figure2_novelty.py` | Figure 2 and the genus-expansion permutation |
| `scripts/25_make_step2_tables.py` | Supplementary tables S4 and S5 |
| `scripts/88_unassigned_clade_coherence.py` | Genus-unassigned tips grouped into clades |
| `scripts/89_red_genus_check.py` | Relative evolutionary divergence of unassigned genomes |
| `scripts/90_figure_family_tree.py` | Figure S2, family tree with divergence and assignment tracks |
| `scripts/111_verify_pooled_drep_overlap.py` | Pooled clusters checked for cross-set membership |

## Step 3. Genus composition against comparison catalogs

The EHI, Youngblut and EHI newt genome sets are classified against GTDB r220 and compared with the wild catalog by genus.

| File | Purpose |
|---|---|
| `scripts/26_stage_ehi_nonherptile.py` | EHI mammal set staged |
| `jobs/27_gtdbtk_ehi_r220.sh` | EHI classification, identify and align |
| `jobs/28_gtdbtk_ehi_classify_resume.sh` | EHI classification, classify step |
| `scripts/29_stage_ehi_amphibian.py` | EHI newt set staged |
| `jobs/30_gtdbtk_ehi_amphibian.sh` | EHI newt classification |
| `jobs/31_gtdbtk_youngblut.sh` | Youngblut classification |
| `scripts/32_pooled_drep_composition.py` | Clusters resolved to units per set |
| `scripts/33_turnover_nestedness.py` | Turnover, nestedness, thresholds, accumulation |
| `scripts/34_four_catalog_genus_table.py` | Genus recovery blocks and matched Jaccard |
| `scripts/35_amphibian_genus_replication.py` | Recovery across the two amphibian catalogs |
| `scripts/36_figure3_cross_catalog.py` | Figure 3 |
| `scripts/37_make_step3_table.py` | Supplementary table S6 |

## Step 4. Read profiling against genome recovery

Genus-level read classifications are compared with the genomes recovered from the same samples, for genera whose names map between GTDB and NCBI.

| File | Purpose |
|---|---|
| `scripts/38_gtdb_ncbi_genus_map.py` | GTDB genera mapped onto NCBI names |
| `scripts/39_gtdb_ncbi_reciprocal.py` | Reciprocal filter at 70 percent |
| `scripts/40_bracken_wild_bacillota.py` | Read profiles summarised by phylum and genus |
| `scripts/41_bracken_reciprocal_join.py` | Reads joined to genome recovery |
| `scripts/42_figure_reads_vs_genomes.py` | Figure S1 |
| `scripts/43_make_step4_table.py` | Supplementary table S7 |

## Step 5. Gene content of *Anaerotruncus* and *Paludihabitans*

Genera are tested for interleaving of amphibian and other genomes on a joint tree. Orthologous groups and CAZy families are then modelled against host group and genome completeness.

| File | Purpose |
|---|---|
| `scripts/44_extract_ref_msa.py` | Reference alignments extracted and masked |
| `scripts/45_build_rep_tree_msa.py` | Query alignments assembled |
| `scripts/46_build_figure_tree_msa.py` | Tree input combined with outgroup |
| `jobs/47_figure_tree.sh` | Joint tree inferred |
| `scripts/48_add_ref_genus_to_tree_meta.py` | Genus assignments joined onto reference tips |
| `scripts/49_check_genus_interleaving.py` | Interleaving tested by Fitch parsimony |
| `scripts/50_stage_focal_genus_proteomes.py` | Focal proteomes staged |
| `jobs/51_mmseqs_focal_pangenomes.sh` | Protein clustering |
| `jobs/52_eggnog_focal.sh` | Orthologous group assignment |
| `scripts/53_merge_clusters_by_og.py` | Clusters merged by orthologous group |
| `jobs/54_checkm2_focal.sh` | Completeness and contamination |
| `scripts/55_run_happi_focal.R` | Clustering parameter comparison |
| `scripts/56_run_happi_merged.R` | Prevalence modelled against completeness |
| `jobs/57_happi_merged.sh` | Real fit and two permutations |
| `scripts/58_genus_filter_merged.py` | Direction required to agree within genera |
| `scripts/59_figure_gene_content.py` | Figure 5 |
| `scripts/60_stage_cazy_targets.py` | Proteomes staged for CAZy annotation |
| `jobs/61_cazy_hmmsearch.sh` | dbCAN search |
| `scripts/62_parse_cazy_focal.py` | Hits filtered and reduced to a family matrix |
| `scripts/63_run_happi_cazy.R` | CAZy prevalence modelled against completeness |
| `jobs/64_happi_cazy.sh` | Real fit and two permutations |
| `scripts/65_cazy_untested_families.py` | Rare families scanned across unassigned clades |
| `scripts/66_extract_pfam_models.py` | Individual Pfam models extracted |
| `jobs/67_annot_154.sh` | Pfam and KofamScan annotation |
| `scripts/68_parse_annot_154.py` | Annotation parsed into presence matrices |
| `scripts/69_annot_rate_by_arm.py` | Per-protein annotation rate compared between sets |
| `scripts/84_figure_cazy_tree_heatmap.py` | Figure S3, CAZy family heatmap |
| `scripts/85_make_step5_tables.py` | Supplementary tables S8 and S9 |

## Step 6. Gene content of the *Angelakisella* neighborhood

Protein clusters and orthologous groups of the *Angelakisella* neighborhood are compared between the amphibian clade and the other genomes.

| File | Purpose |
|---|---|
| `scripts/91_angelakisella_matrices.py` | Neighborhood genome set and presence matrices in two currencies |
| `scripts/92_stage_diamond_queries.py` | Cluster member proteins staged for homology search |
| `jobs/93_angelakisella_diamond.sh` | Homology search against reference proteomes |
| `scripts/94_classify_diamond_hits.py` | Clusters classified with shared-cluster positive control |
| `scripts/95_nohit_family_members.py` | Membership of the family without reference homologs |
| `jobs/96_nohit_family_tblastn.sh` | Family searched by tblastn in the reference assemblies |
| `scripts/97_nohit_family_hmmscan.sh` | Domain identification of the family |
| `scripts/98_stage_emapper_gap.py` | Unannotated genomes staged |
| `jobs/99_angelakisella_emapper.sh` | eggNOG annotation, first set |
| `scripts/100_stage_emapper_gap2.py` | Additional genomes staged |
| `jobs/101_angelakisella_emapper2.sh` | eggNOG annotation, second set |
| `scripts/102_happi_metadata.py` | Completeness joined onto test genomes |
| `scripts/103_run_happi_angelakisella.R` | Prevalence modelled against completeness |
| `jobs/104_angelakisella_happi.sh` | Real fit and two permutations |
| `scripts/105_block_privacy.py` | Private units per clade in both currencies |
| `scripts/106_kdp_verify.py` | Kdp locus verified from annotations and adjacency |
| `scripts/107_refenriched_check.py` | Reference-enriched groups annotated from member proteins |
| `jobs/108_angelakisella_aai.sh` | Amphibian-to-reference AAI over 100 genome pairs |
| `scripts/109_figure_angelakisella.py` | Figure 7, neighborhood tree and heatmaps |
| `scripts/110_aro_hmm_check.sh` | Chorismate-pathway genes searched by profile HMM |

## Step 7. Biosynthetic gene clusters

Gene clusters are called with antiSMASH in five genome sets. Counts are examined against assembly contiguity, and product classes are compared between sets.

| File | Purpose |
|---|---|
| `scripts/70_stage_bgc_input.py` | Amphibian genomes staged |
| `jobs/71_antismash_amphibian.sh` | antiSMASH, amphibian set |
| `scripts/72_parse_antismash_amphibian.py` | Amphibian output parsed |
| `scripts/73_stage_bgc_refs.py` | Reference genomes staged |
| `jobs/74_antismash_refs.sh` | antiSMASH, reference set |
| `scripts/75_parse_antismash_refs.py` | Reference output parsed |
| `scripts/76_stage_bgc_endotherm.py` | Comparison genomes staged |
| `jobs/77_antismash_endotherm.sh` | antiSMASH, comparison sets |
| `scripts/78_parse_antismash_endotherm.py` | Comparison output parsed |
| `scripts/79_assembly_quality_arms.py` | Contiguity measured from staged fastas |
| `scripts/80_assembly_quality_all_arms.py` | Comparison sets added |
| `scripts/81_bgc_density_and_carriage.py` | Density per megabase and carriage |
| `scripts/82_bgc_class_composition.py` | Class composition with the fragmentation gate |
| `scripts/83_figure_bgc_contiguity.py` | Figure 8 |
| `scripts/86_make_step7_table.py` | Supplementary table S10 |

## Step 8. Tests with relatedness and completeness

Earlier comparisons are tested with genus, completeness and relatedness in the model. Each script prints its decision rules before its results.

| File | Purpose |
|---|---|
| `scripts/113_variance_partition_all_arms.py` | Variation in protein-cluster content split between genus and genome set |
| `scripts/114_genus_overlap_null.py` | Genus overlap between catalogs against two chance models |
| `scripts/115_direction_agreement_r8_r15.py` | Direction agreement between focal genera and Angelakisella |
| `scripts/116_within_genus_relatedness.py` | Gene sets tested with relatedness and completeness |
| `scripts/117_kdp_focal_check.py` | Kdp gene identity, prevalence, locus structure and relatedness |
| `scripts/118_genome_size_within_genus.py` | Genome size compared within the focal genera |
| `scripts/119_pyrg_thyx_check.py` | Sequence check of pyrG and thyX in Angelakisella, and the two pyrG lists |
| `scripts/test_119_pyrg_thyx_check.py` | Unit tests for the script above |
| `scripts/120_cdg_protein_counts.py` | Number of GGDEF/EAL proteins and of their domain combinations, tested with relatedness and completeness |
| `scripts/test_120_cdg_protein_counts.py` | Unit tests for the script above |

## Step 9. Amphibian hosts only, and one genome per animal

The amphibian and reference comparisons are repeated without one lizard genome that was first counted as amphibian, and with one genome per animal.

| File | Purpose |
|---|---|
| `scripts/121_amphibian_only_rerun.py` | Scripts 49, 53, 56, 63, 58, 116, 117, 118, 120, 115, 69, 85 and 59 repeated without the lizard genome |
| `scripts/test_121_amphibian_only_rerun.py` | Unit tests for the script above |
| `scripts/122_figure_cdg_counts.py` | Figure 6, GGDEF/EAL protein counts and domain combinations |
| `scripts/123_one_genome_per_animal.py` | Tests with one genome per animal, output in `results/one_per_animal/` |
| `scripts/test_123_one_genome_per_animal.py` | Unit tests for the script above |
| `scripts/124_cdg_counts_genome_size.py` | GGDEF/EAL protein counts with estimated genome size in the model, output in `results/cdg_counts_genome_size/` |
| `scripts/test_124_cdg_counts_genome_size.py` | Unit tests for the script above |

## Check of the read profiles

| File | Purpose |
|---|---|
| `scripts/125_bracken_database_check.py` | Whether each genus of Table S7 is in the Kraken2 database, and in how many samples it has reads |
| `config/pluspf_20251015_genera.tsv` | Genera in that database, from the `inspect.txt` published with it |
