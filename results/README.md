# Result tables

| Files | Status |
|---|---|
| `amphibian_only/` | **Current.** 97 amphibian and 26 reference genomes (script 121) |
| `one_per_animal/` | **Current.** One amphibian genome per animal (script 123) |
| `variance_partition_all_arms.tsv` | Current (script 113) |
| `genus_overlap_null.tsv` | Current (script 114) |
| `pyrg_thyx_check*.tsv` | Current (script 119) |
| `within_genus_relatedness_curation.tsv`, `within_genus_relatedness_set_members.tsv` | Gene set selection of script 116, made with the lizard genome included. The corrected run chose the same sets |
| `direction_agreement_r8_r15*.tsv` | **Superseded** by `amphibian_only/` |
| `within_genus_relatedness.tsv` and its `_scores`, `_sets` and `_provenance` tables | **Superseded** by `amphibian_only/` |
| `kdp_focal_check*.tsv` | **Superseded** by `amphibian_only/` |
| `genome_size_within_genus*.tsv` | **Superseded** by `amphibian_only/` |
| `cdg_protein_counts*.tsv` | **Superseded** by `amphibian_only/` |

The superseded tables come from the first run, which counted one lizard genome
(UBA866 UHM207.23041_R.bin.56) as amphibian. Do not quote them. They keep their
names because script 121 reads them for `amphibian_only/before_after.tsv`, where
old and new values are side by side.

Script 123 ran at commit 40f52c0, and `one_per_animal/provenance.tsv` records the
checksum of that version. Afterwards only the wording of comments and printed
text in the script changed, not its logic, and one line of
`logs/one_genome_per_animal.log` was edited to match.

Figure S3 (`figures/Figure_cazy_tree_heatmap.pdf`) is drawn without the lizard genome:
124 genomes in panel a, 123 of them tested. The first version is in
`figures/with_lizard_genome/`. `amphibian_only/cazy_tree_heatmap_order.tsv` lists the
rows of the figure.

`config/ehi_animals.tsv` lists the animal of
each EHI newt genome used by script 123.
