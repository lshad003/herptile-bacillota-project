# Herptile gut Bacillota_A

Code, figures and supplementary tables for the manuscript

Shadmani L, et al. In preparation.

## Overview

This repository holds the analyses of Bacillota_A genomes recovered from amphibian and reptile gut metagenomes. The catalog has 2,229 metagenome-assembled genomes (MAGs), dereplicated at 95% average nucleotide identity (ANI) into 1,171 species-level genome bins (SGBs). The study compares the catalog with GTDB and with other animal gut genome catalogs, with a focus on Ruminococcaceae. It also compares gene content, genome size and biosynthetic gene clusters between amphibian and reference genomes.

## Data availability

- The study uses 174 metagenomes, one sequencing run each, in two NCBI BioProjects:
  - [PRJNA1515299](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1515299): 124 runs, publicly released.
  - PRJNA1264678: 50 runs, submitted to NCBI and not publicly released yet.
- Of the 2,229 MAGs, 59 are included in a genome submission under PRJNA1264678 and are not publicly released yet. Accession information for the remaining 2,170 MAGs will be provided when available.
- The comparison genomes come from the Earth Hologenome Initiative (EHI) catalog ([Gaun et al. 2025, GigaScience 14:giaf102](https://doi.org/10.1093/gigascience/giaf102)), the animal gut catalog of [Youngblut et al. 2020, mSystems 5:e01045-20](https://doi.org/10.1128/mSystems.01045-20), and GTDB release r220.

## Taxonomy

- Reference genomes and taxonomic names: GTDB release r220 (GTDB-Tk v2.4.1).
- *Paludihabitans* is named UBA866 in GTDB r220. File names, tables and scripts use UBA866.

## Repository layout

- `figures/`: manuscript figures (PDF)
- `tables/`: Supplementary Tables S1 to S10 (TSV)
- `scripts/`: analysis scripts and their unit tests
- `jobs/`: SLURM job scripts
- `config/`: input lists
- `results/`: result tables of scripts 113 to 123. `results/README.md` says which are current
- `logs/`: run logs of scripts 113 to 123. `logs/README.md` says which are current
- `docs/`: full script index, by analysis step

Scripts in `scripts/` and `jobs/` share one numbered series. The number identifies a script; it is not a run order.

## Figures and tables

### Main figures

- **Figure 1.** Sampling, genome quality, dereplication by family and chimerism screen. File: `Figure1_catalog.pdf`. Script: `10_figure1_catalog.py`.
- **Figure 2.** Species-level novelty against GTDB r220 and expansion by genus. File: `Figure2_novelty_expansion.pdf`. Script: `24_figure2_novelty.py`.
- **Figure 3.** Genus overlap between genome catalogs. File: `Figure3_cross_catalog_overlap.pdf`. Script: `36_figure3_cross_catalog.py`.
- **Figure 4.** Recovery of genomic features against feature length. File: `Figure_feature_length_ratio.pdf`. Script: `87_figure_feature_length_ratio.py` (to be added).
- **Figure 5.** Gene content of *Anaerotruncus* and *Paludihabitans*. File: `Figure_gene_content.pdf`. Script: `59_figure_gene_content.py`, run by `121_amphibian_only_rerun.py`.
- **Figure 6.** GGDEF/EAL proteins and domain combinations per genome. File: `Figure_cdg_counts.pdf`. Script: `122_figure_cdg_counts.py`.
- **Figure 7.** *Angelakisella* neighborhood tree with gene content heatmaps. File: `Figure_angelakisella_neighborhood_heatmap.pdf`. Script: `109_figure_angelakisella.py`.
- **Figure 8.** Biosynthetic gene cluster counts against assembly contiguity. File: `Figure_bgc_contiguity.pdf`. Script: `83_figure_bgc_contiguity.py`.

### Supplementary figures

- **Figure S1.** Read profiles compared with recovered genomes. File: `Figure_reads_vs_genomes.pdf`. Script: `42_figure_reads_vs_genomes.py`.
- **Figure S2.** Ruminococcaceae tree with relative evolutionary divergence and genus assignment. File: `Figure_family_tree_red.pdf`. Script: `90_figure_family_tree.py`.
- **Figure S3.** CAZy families across the focal genomes. File: `Figure_cazy_tree_heatmap.pdf`. Script: `84_figure_cazy_tree_heatmap.py`. **Superseded, to be redrawn before manuscript submission.** This version reports 124 tested genomes and includes one lizard genome. The corrected analysis used 123 genomes, and its values are in Table S9.

### Supplementary tables

- **Table S1.** Representatives that meet the strict chimerism criterion. File: `TableS1_strict_chimerism.tsv`. Script: `11_make_step1_tables.py`.
- **Table S2.** MAGs and SGBs by family. File: `TableS2_catalog_by_family.tsv`. Script: `11_make_step1_tables.py`.
- **Table S3.** Recovery of rRNA and tRNA genes. File: `TableS3_feature_recovery.tsv`. Script: `11_make_step1_tables.py`.
- **Table S4.** Wild SGBs and GTDB r220 species clusters by genus. File: `TableS4_genus_expansion.tsv`. Script: `25_make_step2_tables.py`.
- **Table S5.** Dereplication clusters with genomes from more than one set. File: `TableS5_multiarm_clusters.tsv`. Script: `25_make_step2_tables.py`.
- **Table S6.** Ruminococcaceae genera by catalog. File: `TableS6_four_catalog_genus_recovery.tsv`. Script: `37_make_step3_table.py`.
- **Table S7.** Genera compared between read profiles and genomes. File: `TableS7_read_recovery_testability.tsv`. Script: `43_make_step4_table.py`.
- **Table S8.** Interleaving of amphibian and other genomes by genus. File: `TableS8_genus_interleaving.tsv`. Script: `85_make_step5_tables.py`, run by `121_amphibian_only_rerun.py`.
- **Table S9.** CAZy families that differ in prevalence. File: `TableS9_cazy_significant_families.tsv`. Script: `85_make_step5_tables.py`, run by `121_amphibian_only_rerun.py`.
- **Table S10.** Biosynthetic gene cluster classes by genome set. File: `TableS10_bgc_class_composition.tsv`. Script: `86_make_step7_table.py`.

The folders `figures/with_lizard_genome/` and `tables/with_lizard_genome/` hold earlier versions of Figure 5 and Tables S8 and S9. They are superseded and should not be used.

## Software

Analyses were run on the UC Riverside high-performance computing cluster under SLURM. Scripts use the file paths of that cluster and need to be edited to run elsewhere.

GTDB-Tk 2.4.1 (GTDB r220), dRep 3.5.0, CheckM1, CheckM2 1.1.0, GUNC 1.0.6,
MMseqs2, Prodigal V2.6.3, FastTree 2.1.11, HMMER 3.4, Pfam 35.0 and 38.2,
KofamScan 1.3.0 (KEGG 97.0), dbCAN v13.0, eggNOG-mapper, antiSMASH 7.1.0,
barrnap 0.9, tRNAscan-SE 2.0.12, happi (R).

## Further documentation

- `docs/script_index.md`: every script with a one-line description, grouped by analysis step.
- `results/README.md` and `logs/README.md`: which result tables and logs are current.

## Contact

Leila Shadmani (lshad003@ucr.edu)
