# Herptile gut Bacillota_A: analysis record

This repository documents the analyses used to characterize Bacillota_A
genomes recovered from reptile and amphibian gut metagenomes, determine how
much of that diversity is represented in existing genome databases, compare
Ruminococcaceae composition across separate genome catalogs, and examine
gene-content differences both where host origin can be separated from
bacterial lineage and where the two remain confounded, alongside
biosynthetic feature comparisons.

Each step below summarizes the analysis, its main result, the scripts used,
and the resulting figures or supplementary tables.

## Steps

### Step 1. Catalog construction and quality assessment

Bacillota_A MAGs recovered from herptile faecal metagenomes are dereplicated
into species-level genome bins, and each representative is assessed for
chimerism and for the rRNA and tRNA features required by the MIMAG standard.
Feature recovery is measured in a set of GTDB reference genomes as well, using
one parsing pipeline for both, so that the two are comparable.

**Main result.** The catalog contains 2,229 Bacillota_A MAGs, dereplicated at 95% ANI to 1,171 SGB representatives, including 718 with at least one wild-derived MAG. Genome-quality screens supported the integrity of the catalog. Comparison with GTDB Ruminococcaceae references showed that short genomic features are recovered at comparable rates in both sets, while recovery of longer features tracks assembly contiguity, which sets the expectation for the long-feature analyses later in the study.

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
| `scripts/87_figure_feature_length_ratio.py` | Feature recovery against feature length |

Output: `figures/Figure1_catalog.pdf`, `figures/Figure_feature_length_ratio.pdf`, `tables/TableS1` to `TableS3`

### Step 2. Novelty against GTDB r220

Representatives of the wild species-level genome bins are classified against
GTDB r220 to establish how many fall outside existing species clusters, and
per-genus counts are compared against the species clusters GTDB already holds
for the same genus. The species-level result is then checked at genome level by
dereplicating the Ruminococcaceae representatives together with four comparison
sets in a single run, so that any shared species cluster would be recovered
directly rather than inferred from taxonomy.

**Main result.** Of the 718 wild SGB representatives, 715 (99.6%) had no match to an existing GTDB r220 species cluster. Joint dereplication at 95% ANI with four external genome sets produced no cluster containing both a wild-catalog genome and a genome from any other set, while 57 clusters contained genomes from more than one external set, so cross-set clustering did occur in the same run. Within Ruminococcaceae, expansion was concentrated in particular genera: eight held at least twice as many wild SGBs as GTDB r220 species clusters, whereas no more than five genera reached that level in any of 9,999 permutations that redistributed the same SGBs in proportion to existing GTDB representation (p = 0.0001). The twofold threshold was chosen after inspecting the data, so this is exploratory. Novelty also extended above species level: 215 of 718 wild representatives (29.9%), including 25 of the 220 wild Ruminococcaceae, had no GTDB genus assignment, and relative evolutionary divergence supported these as deeper phylogenetic placements rather than classification failures. No names are proposed, since the genomes placing deepest are also the least contiguous.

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
| `scripts/90_figure_family_tree.py` | Family tree with divergence and assignment tracks |
| `scripts/111_verify_pooled_drep_overlap.py` | Pooled clusters checked for cross-set membership |

Output: `figures/Figure2_novelty_expansion.pdf`, `figures/Figure_family_tree_red.pdf`, `tables/TableS4`, `tables/TableS5`

### Step 3. Genus composition against comparison catalogs

Ruminococcaceae genome sets from the EHI and Youngblut catalogs and a second
amphibian catalog are classified against GTDB r220 on the same
taxonomy, then resolved into one unit per catalog per dereplication cluster so
that the four genus pools are counted in the same currency. Pool differences
are partitioned into turnover and nestedness, tested for sensitivity to the
evidence threshold, and checked against accumulation curves, since a genus
missing from a small catalog may reflect sampling rather than absence.

**Main result.** Ruminococcaceae genus composition in the wild catalog differs from the EHI comparison catalog by replacement rather than nested loss. Both sets hold 23 genera and share four, giving Sørensen dissimilarity 0.826 with no nestedness component. The EHI newt catalog, which samples different animals but shares the EHI pipeline, is closer to the wild catalog than to the EHI set, with all 14 EHI newt genera represented among the 23 wild genera. No set has saturated, so absences in the smaller catalogs should be interpreted cautiously.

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

Output: `figures/Figure3_cross_catalog_overlap.pdf`, `tables/TableS6`

### Step 4. Read profiling against genome recovery

Genus-level read classifications from the wild samples are compared against the
genomes recovered from the same material. Because GTDB and NCBI genus names do
not correspond one to one, the comparison is restricted to genera whose names
map reciprocally between the two taxonomies, and genera failing that criterion
are reported as untestable rather than as undetected.

**Main result.** Comparison between genome recovery and NCBI-based read profiling is limited by taxonomy rather than by the number of genomes recovered. Of 123 genera in the wild catalog, only 27 have reciprocal GTDB to NCBI genus mappings permitting an unambiguous comparison; 39 of the remainder carry placeholder names with no NCBI equivalent on any reference genome. Among the 27, 14 were classified in reads and 13 were recovered as genomes without any genus-level read assignment. This step measures an interoperability limit between two taxonomies rather than providing a complete abundance comparison.

| File | Purpose |
|---|---|
| `scripts/38_gtdb_ncbi_genus_map.py` | GTDB genera mapped onto NCBI names |
| `scripts/39_gtdb_ncbi_reciprocal.py` | Reciprocal filter at 70 percent |
| `scripts/40_bracken_wild_bacillota.py` | Read profiles summarised by phylum and genus |
| `scripts/41_bracken_reciprocal_join.py` | Reads joined to genome recovery |
| `scripts/42_figure_reads_vs_genomes.py` | Reads versus genomes figure |
| `scripts/43_make_step4_table.py` | Supplementary table S7 |

Output: `figures/Figure_reads_vs_genomes.pdf`, `tables/TableS7`

### Step 5. Gene content where host and lineage can be separated

Gene-content associations with host origin are interpretable only in genera
where amphibian and reference genomes are phylogenetically interleaved, so
that host origin and lineage are not perfectly confounded, so a joint tree is
built first and genera are tested for interleaving before any functional
comparison. Within the two qualifying genera, protein clusters are merged into
orthologous groups and carbohydrate-active enzyme families are annotated on an
independent layer. Both are modelled against genome completeness, since the
sets differ in it, and both are checked against label permutations. Per-protein
annotation rate is measured separately, because it sets the direction in which
any remaining bias runs.

**Main result.** Gene content comparisons were restricted to the two genera in which amphibian and reference genomes are phylogenetically interleaved, so that host origin and lineage are not perfectly confounded. The comparison uses 97 amphibian and 26 reference genomes. Of 3,336 orthologous groups constructed, 3,269 were fitted and 624 differed in detectable prevalence after correction for genome completeness. Two label permutations returned zero of 3,269. Carbohydrate-active enzyme families were tested independently on the same genomes, with 22 of 196 testable families differing and both permutations returning zero.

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
| `scripts/59_figure_gene_content.py` | Gene content figure |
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
| `scripts/84_figure_cazy_tree_heatmap.py` | CAZy family heatmap |
| `scripts/85_make_step5_tables.py` | Supplementary tables S8 and S9 |

Output: `figures/Figure_gene_content.pdf`, `figures/Figure_cazy_tree_heatmap.pdf`, `tables/TableS8`, `tables/TableS9`

These numbers, the gene content figure and both tables come from the corrected
run (Step 9). The CAZy heatmap still draws the excluded lizard genome as one of
its rows. The families tested and their significance are the same without it.

### Step 6. Gene content where host and lineage cannot be separated
In Angelakisella, all 31 amphibian genomes (21 wild-catalog genomes and 10
EHI newt genomes) form a single clade within the GTDB-defined genus,
separate from 26 non-amphibian genomes. Host origin and bacterial lineage
therefore cannot be separated in this genus. Rather than testing for a
host-origin association, this analysis asks whether the replicated
amphibian-associated lineage carries a distinct functional repertoire,
described throughout as clade-associated. Because sequence-identity
clustering can split divergent orthologs, apparent clade-specific MMseqs
clusters were first audited by homology search against the reference
proteomes, using clusters shared between groups as a positive control. Gene
content was then represented by eggNOG orthologous groups and tested with
the same completeness-aware framework and label-permutation controls used
for the interleaved genera.

**Main result.** Of 67 MMseqs protein clusters that were near-fixed in the
amphibian clade and near-absent from the other Angelakisella genomes, 66
had detectable reference homologs; their median best-hit identity was 56%,
closely matching the measured mean amphibian-to-reference AAI of 55.8%
(range 52.1 to 59.1% across a 10 x 10 genome subset, 100 pairwise comparisons). Across the 61-genome neighborhood, MMseqs
clustering produced 3.1-fold more units than ortholog-level representation,
showing that much of the apparent clade-specific protein content reflected
sequence divergence rather than gene gain or loss. After orthology
correction and completeness-aware testing, 866 of 3,023 fitted orthologous
groups differed between the amphibian clade and other Angelakisella genomes
(504 amphibian-enriched and 362 reference-enriched), while both
permuted-label controls produced zero significant groups. Eight orthologous
groups were near-fixed in the amphibian clade and near-absent elsewhere,
including an adjacent kdpAB potassium-transport locus, which also occurs
in 2 of the 26 non-amphibian genomes, and an FkbH-like family, which occurs
in none of them. Reference-enriched groups included the chorismate-synthesis genes aroB, aroC
and aroF, which were not detected in the amphibian genomes by profile search.
The distribution of pyrG and thyX is not interpreted, because housekeeping
gene recovery in the amphibian genomes fell below the preset threshold
(Step 8).

| File | Purpose |
| --- | --- |
| `scripts/91_angelakisella_matrices.py` | Neighborhood genome set and presence matrices in two currencies |
| `scripts/92_stage_diamond_queries.py` | Cluster member proteins staged for homology search |
| `jobs/93_angelakisella_diamond.sh` | Homology search against reference proteomes |
| `scripts/94_classify_diamond_hits.py` | Clusters classified with shared-cluster positive control |
| `scripts/95_nohit_family_members.py` | Membership of the family without reference homologs |
| `jobs/96_nohit_family_tblastn.sh` | Absence closed by translated search against reference assemblies |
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
| `scripts/109_figure_angelakisella.py` | Neighborhood tree and two-currency heatmap |
| `scripts/110_aro_hmm_check.sh` | Chorismate-pathway absence verified by profile HMM |

Output: `figures/Figure_angelakisella_neighborhood_heatmap.pdf`


### Step 7. Biosynthetic gene clusters

Biosynthetic gene clusters are detected in all five sets and counted separately
as complete and as contig-edge, since a fragmented assembly splits clusters and
loses their boundaries. Cluster counts are then examined against assembly
contiguity within each set before any between-set statement is made, and product
class composition is compared only for classes whose proportion does not track
contiguity within sets.

**Main result.** Total antiSMASH region recovery is similar across the five Ruminococcaceae genome sets, whereas recovery of complete clusters depends on assembly contiguity. Complete-region counts track contig N50 within every set (Spearman rho 0.54 to 0.73) while total-region counts do not (rho 0.01 to 0.25), and at matched N50 of 40 to 80 kb the wild amphibian, EHI newt and GTDB sets give 0.67, 0.65 and 0.68 complete regions per genome. Class composition was compared among Ruminococcaceae genomes with at least two antiSMASH regions and an available N50 (118 wild amphibian, 102 EHI newt, 201 EHI mammal, 20 Youngblut and 794 GTDB genomes). Three of nine product classes passed the fragmentation gate, and in all three both amphibian sets differ from the three comparison sets in the same direction: RRE-containing regions form a smaller mean share per genome (0.073 and 0.030 against 0.169 to 0.178), NRPS-like regions a larger share (0.062 and 0.124 against 0.004 to 0.028), and arylpolyene regions were not detected in the amphibian subsets and are rare elsewhere (0.005 to 0.020). These comparisons are descriptive and do not establish biosynthetic novelty.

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
| `scripts/83_figure_bgc_contiguity.py` | Figure |
| `scripts/86_make_step7_table.py` | Supplementary table S10 |

Output: `figures/Figure_bgc_contiguity.pdf`, `tables/TableS10`


### Step 8. Closing checks

These analyses test how far the earlier comparisons hold once genus, genome
completeness and relatedness are taken into account. Each script prints its
decision rules before its results, and a rule that is not met is reported as
such.

**Main result.** Across 1,608 genomes, genus explains far more variation in
protein-cluster content than genome set does after genus (adjusted R2 0.360
against 0.004), although most variation is unexplained and the two terms are
not cleanly separable. All 14 EHI newt genera also occur in the wild catalog
(2.4 expected by chance), while the overlap of the wild and EHI mammal genera
is not distinguishable from chance. Direction agreement between the focal
genera and Angelakisella does not establish independent recurrence, because
groups significant in neither comparison also agreed more often than the fixed
50% limit (57.0%).

In Anaerotruncus and UBA866 (97 amphibian and 26 reference genomes), two gene
sets and one locus chosen from Step 5 remain more prevalent in amphibian
genomes after genus, completeness and relatedness are modelled: genes with
GGDEF or EAL domains (+0.344 of the set, p = 1.6e-10), flagellar genes (+0.351,
p = 5.7e-05) and the kdpABC core genes (+0.529, p = 3.5e-07). The flagellar
difference is not significant in UBA866 alone (p = 0.061). With relatedness
fixed at its maximum, the flagellar (p = 0.0048) and kdpABC (p = 0.15)
differences no longer pass their cutoffs. The type IV pilus set was not tested,
because no orthologous group met the evidence rule. No genome size difference
was detected (+6.9%, 95% interval -4.8 to +20.0%, p = 0.26), which does not
show that sizes are the same. With log10 N50 in the model the estimate is +12.7%
(0.2 to 26.7%, p = 0.047), which also misses the cutoff of 0.030.

In Angelakisella, pyrG and thyX cannot be judged: housekeeping gene recovery in
the amphibian genomes was 65.2%, below the preset 70%. KofamScan and Pfam
identify pyrG in the same 24 of the 125 genomes first screened in the two genera.

The gene sets in this step were selected from Step 5, so these are robustness
checks and not independent discoveries. They describe associations with host
origin, and differential recovery of the tested genes is not excluded.

**Protein counts.** The same amphibian genomes also encode more proteins with
GGDEF or EAL domains (count plus one 3.81 times higher, 95% interval 2.88 to
5.05, p = 3.9e-16) and more distinct domain combinations on them (2.93 times,
2.19 to 3.93, p = 3.3e-11). Both differences hold in each genus, when only
complete proteins are counted, and with relatedness fixed at its maximum.
Whether the combinations are more numerous than the number of proteins predicts
cannot be judged, because too few genomes of the two groups have similar
protein numbers. This test followed from the medians of the same genomes. It
describes predicted proteins, not signaling activity.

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

Output: tables in `results/` and run logs in `logs/`

The numbers above come from the corrected run in Step 9. The first run, with the
lizard genome, is kept in `results/` and `logs/`.


### Step 9. Correction to amphibian hosts only

The wild catalog also holds genomes from lizards. The amphibian group of Steps 5
and 8 was first taken from catalog names. The host records show that 97 of its
98 genomes came from amphibians and that one, UBA866 UHM207.23041_R.bin.56, came
from a lizard (Plestiodon fasciatus). It stays in the catalog and in the tree,
and is left out of the amphibian and reference comparisons. All 21 wild
Angelakisella genomes came from amphibians. The three other wild lizard genomes
of the family were also left out of the interleaving test.

**Main result.** No conclusion changed. Both genera keep their host transitions
(seven and five), the same 22 CAZy families differ, and every test in Step 8
gives the same verdict. Old and new values are side by side in
`results/amphibian_only/before_after.tsv`.

| File | Purpose |
|---|---|
| `scripts/121_amphibian_only_rerun.py` | Scripts 49, 53, 56, 63, 58, 116, 117, 118, 120, 115, 69, 85 and 59 repeated without the lizard genome |
| `scripts/test_121_amphibian_only_rerun.py` | Unit tests for the script above |
| `scripts/122_figure_cdg_counts.py` | Figure of GGDEF/EAL protein counts and domain combinations |

Script 121 ran at commit f6eaf28, when `tables/` still held the first versions.
The caption notes that script 59 prints at the end of the log contain fixed text
from the first run. The current values are 97 amphibian genomes, 0 of 3,269 in
both permutations, 420 groups passing the within-genus filter and 4 amphibian
genomes in JAAYCI01.

**One genome per animal.** The 81 wild genomes in these comparisons came from 19
animals, and the models do not include animal. Script 123 repeats the tree-based
tests of scripts 116, 117 and 120 with one amphibian genome drawn per animal
within each genus, 100 times. The animals of the 16 EHI newt genomes (15) are in
`config/ehi_animals.tsv`. The decision rule was fixed before the run.

| Outcome | All genomes | One per animal, median | Draws below the cutoff |
|---|---|---|---|
| GGDEF/EAL proteins, ratio of count + 1 | 3.81 | 3.43 | 100% |
| Domain combinations, ratio of count + 1 | 2.93 | 2.67 | 100% |
| GGDEF/EAL gene set, points | 34.4 | 33.2 | 100% |
| Flagellar gene set, points | 35.1 | 30.3 | 65% |
| KdpABC genes, points | 52.9 | 46.7 | 100% |

All five meet the rule. The flagellar result varies with the genomes drawn, and
draws of the same size that ignore animal vary about as much (64%). With one
genome per animal across both genera (34 amphibian genomes), the flagellar result
misses the cutoff (35% of draws) and the other four meet it in every draw. The
flagellar association is therefore treated as secondary. The flagellar and KdpABC
results do not meet the cutoff with lambda fixed at 1. In UBA866 alone, with one
genome per animal, the KdpABC difference has the same direction but a median p of
0.040, above the cutoff of 0.030 (36% of draws below it).

| File | Purpose |
|---|---|
| `scripts/123_one_genome_per_animal.py` | Tests with one genome per animal, output in `results/one_per_animal/` |
| `scripts/test_123_one_genome_per_animal.py` | Unit tests for the script above |

Output: `results/amphibian_only/`, `figures/Figure_gene_content.pdf`,
`figures/Figure_cdg_counts.pdf`, `tables/TableS8`, `tables/TableS9`. The first
versions are in `figures/with_lizard_genome/` and `tables/with_lizard_genome/`.


## Software

GTDB-Tk 2.4.1 (GTDB r220), dRep 3.5.0, CheckM1, CheckM2 1.1.0, GUNC 1.0.6,
MMseqs2, Prodigal V2.6.3, FastTree 2.1.11, HMMER 3.4, Pfam 35.0 and 38.2,
KofamScan 1.3.0 (KEGG 97.0), dbCAN v13.0, eggNOG-mapper, antiSMASH 7.1.0,
barrnap 0.9, tRNAscan-SE 2.0.12, happi (R).

## Repository layout

    jobs/      SLURM submission scripts
    scripts/   analysis code
    figures/   final manuscript figures
    tables/    supplementary tables
    config/    input lists
    results/   result tables; results/README.md says which are superseded
    logs/      run logs; logs/README.md says which are superseded

## Manuscript figure map

| Manuscript figure | File |
| --- | --- |
| Figure 1 | `figures/Figure1_catalog.pdf` |
| Figure 2 | `figures/Figure2_novelty_expansion.pdf` |
| Figure 3 | `figures/Figure3_cross_catalog_overlap.pdf` |
| Figure 4 | `figures/Figure_feature_length_ratio.pdf` |
| Figure 5 | `figures/Figure_gene_content.pdf` |
| Number to be decided | `figures/Figure_cdg_counts.pdf` |
| Figure 6 | `figures/Figure_angelakisella_neighborhood_heatmap.pdf` |
| Figure 7 | `figures/Figure_bgc_contiguity.pdf` |
| Figure S1 | `figures/Figure_reads_vs_genomes.pdf` |
| Figure S2 | `figures/Figure_family_tree_red.pdf` |
| Figure S3 | `figures/Figure_cazy_tree_heatmap.pdf` |
