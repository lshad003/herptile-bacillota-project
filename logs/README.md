# Run logs

| Log | Status |
|---|---|
| `amphibian_only_rerun.log` | **Current** for scripts 115, 116, 117, 118 and 120 (run by script 121) |
| `one_genome_per_animal.log` | **Current** (script 123) |
| `figure_cazy_tree_heatmap.log` | **Current** (script 84, Figure S3) |
| `variance_partition_all_arms.log`, `genus_overlap_null.log`, `pyrg_thyx_check.log` | Current (scripts 113, 114 and 119) |
| `kdp_database_check.log`, `within_genus_relatedness_curation.log`, `within_genus_relatedness_sets_only.log` | Checks made before the first runs of scripts 116 and 117 |
| `test_119_pyrg_thyx_check.log`, `test_120_cdg_protein_counts.log` | Unit tests |
| `direction_agreement_r8_r15.log`, `within_genus_relatedness.log`, `kdp_focal_check.log`, `genome_size_within_genus.log`, `cdg_protein_counts.log` | **Superseded.** First run, with one lizard genome counted as amphibian |

Do not quote numbers from the superseded logs. See `results/README.md`.

Script 123 ran at commit 40f52c0, and `results/one_per_animal/provenance.tsv` records the
checksum of that version. Afterwards only the wording of comments and printed
text in the script changed, not its logic, and one line of
`one_genome_per_animal.log` was edited to match.

Script 121 ran at commit f6eaf28, when `tables/` still held the first versions.
The caption notes that script 59 prints at the end of `amphibian_only_rerun.log`
are fixed text from the first run and do not describe the corrected figure.
