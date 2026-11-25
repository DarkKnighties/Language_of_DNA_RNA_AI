# Experiment 2 — Step 01: Provenance audit

Genomes: 100 (HP 50, NHP 50). Permutations: 5000.

## Categorical fields

`genomes_in_pure_levels_2plus` counts genomes in levels with 2+ genomes that hold only one class. A high value means the field alone predicts the label.

| field | n_levels | n_unknown | mixed_levels | pure_levels | genomes_in_pure_levels | levels_with_2plus_genomes | pure_levels_with_2plus_genomes | genomes_in_pure_levels_2plus | cramers_v | permutation_p |
|---|---|---|---|---|---|---|---|---|---|---|
| bioproject | 50 | 0 | 0 | 50 | 100 | 16 | 16 | 66 | 1 | 0.0002 |
| seq_center | 33 | 22 | 0 | 33 | 78 | 11 | 11 | 56 | 0.947 | 0.0002 |
| platform_raw | 32 | 3 | 3 | 29 | 76 | 14 | 11 | 58 | 0.912 | 0.0002 |
| platform_tech | 5 | 3 | 5 | 0 | 0 | 5 | 0 | 0 | 0.523 | 0.0002 |
| assembler | 11 | 3 | 3 | 8 | 22 | 9 | 6 | 20 | 0.584 | 0.0002 |
| mlst_st | 56 | 7 | 5 | 51 | 68 | 16 | 11 | 28 | 0.862 | 0.0004 |
| country | 24 | 3 | 4 | 20 | 35 | 13 | 9 | 24 | 0.72 | 0.0002 |
| isolation_source_category | 6 | 0 | 2 | 4 | 26 | 4 | 2 | 24 | 0.74 | 0.0002 |
| split | 2 | 0 | 2 | 0 | 0 | 2 | 0 | 0 | 0 | 1 |
| fallback_genbank | 2 | 0 | 2 | 0 | 0 | 2 | 0 | 0 | 0.221 | 0.0544 |

## Numeric fields (HP vs NHP)

| field | n_hp | n_nhp | hp_median | nhp_median | hp_mean | nhp_mean | mannwhitney_p |
|---|---|---|---|---|---|---|---|
| contig_count | 50 | 50 | 4 | 3 | 3.98 | 3.42 | 0.049 |
| chromosomes | 50 | 50 | 1 | 1 | 1 | 1 | nan |
| plasmids | 47 | 48 | 3 | 2 | 3.17 | 2.52 | 0.0265 |
| n50 | 50 | 50 | 5e+06 | 5.08e+06 | 5.01e+06 | 5.12e+06 | 0.137 |
| total_length | 50 | 50 | 5.16e+06 | 5.2e+06 | 5.19e+06 | 5.24e+06 | 0.579 |
| gc_percent | 50 | 50 | 50.7 | 50.6 | 50.7 | 50.6 | 0.117 |
| ambiguous_bases | 50 | 50 | 0 | 0 | 9.15e+03 | 1.54e+05 | 0.00101 |
| ambiguity_percent | 50 | 50 | 0 | 0 | 0.19 | 2.64 | 0.00101 |
| max_contig_ambiguity_percent | 50 | 50 | 0 | 0 | 0.19 | 2.71 | 0.000906 |
| complete_windows | 50 | 50 | 50 | 51 | 50.2 | 51.3 | 0.195 |
| depth_x | 47 | 48 | 100 | 72 | 151 | 162 | 0.335 |
| collection_year | 46 | 46 | 2.02e+03 | 2.02e+03 | 2.01e+03 | 2.01e+03 | 0.526 |
| completion_year | 50 | 50 | 2.02e+03 | 2.02e+03 | 2.02e+03 | 2.02e+03 | 0.611 |
| checkm_compl_final | 50 | 50 | 100 | 99.9 | 99.8 | 99.3 | 5.75e-06 |
| checkm_contam_final | 50 | 50 | 0.1 | 0.135 | 0.313 | 0.246 | 0.383 |

## Top levels: `bioproject`

| bioproject | HP | NHP | total |
|---|---|---|---|
| PRJNA624897 | 0 | 26 | 26 |
| PRJNA607650 | 0 | 7 | 7 |
| PRJNA836696 | 5 | 0 | 5 |
| PRJNA599529 | 0 | 3 | 3 |
| PRJNA650131 | 0 | 3 | 3 |
| PRJNA316786 | 2 | 0 | 2 |
| PRJNA421191 | 2 | 0 | 2 |
| PRJNA218110 | 2 | 0 | 2 |

## Top levels: `platform_raw`

| platform_raw | HP | NHP | total |
|---|---|---|---|
| Illumina MiSeq, Oxford Nanopore MiniION | 0 | 26 | 26 |
| PacBio | 11 | 2 | 13 |
| Oxford Nanopore GridION | 7 | 0 | 7 |
| Illumina NextSeq | 0 | 7 | 7 |
| Oxford Nanopore MiniION | 2 | 4 | 6 |
| Illumina HiSeq | 3 | 0 | 3 |
| unknown | 1 | 2 | 3 |
| PacBio RSII | 3 | 0 | 3 |

## Top levels: `platform_tech`

| platform_tech | HP | NHP | total |
|---|---|---|---|
| Illumina+ONT | 10 | 32 | 42 |
| PacBio | 16 | 3 | 19 |
| ONT | 13 | 5 | 18 |
| Illumina | 5 | 7 | 12 |
| Illumina+PacBio | 5 | 1 | 6 |
| unknown | 1 | 2 | 3 |

## Top levels: `assembler`

| assembler | HP | NHP | total |
|---|---|---|---|
| unicycler | 13 | 29 | 42 |
| flye | 10 | 8 | 18 |
| hgap | 12 | 3 | 15 |
| abyss | 0 | 7 | 7 |
| unknown | 1 | 2 | 3 |
| clc genomics workbench | 3 | 0 | 3 |
| canu | 3 | 0 | 3 |
| spades | 3 | 0 | 3 |

## Top levels: `mlst_st`

| mlst_st | HP | NHP | total |
|---|---|---|---|
| ST10 | 2 | 6 | 8 |
| ST131 | 6 | 1 | 7 |
| unknown | 3 | 4 | 7 |
| ST95 | 2 | 4 | 6 |
| ST410 | 5 | 0 | 5 |
| ST38 | 0 | 3 | 3 |
| ST1193 | 0 | 3 | 3 |
| ST405 | 3 | 0 | 3 |

## Contigs with >= 1.0% ambiguous bases

| sample_id | label | split | bioproject | assembler | platform_raw | contig_id | contig_length | ambiguous_bases | ambiguity_percent | complete_windows |
|---|---|---|---|---|---|---|---|---|---|---|
| ECOLI_062 | NHP | train | PRJNA607650 | abyss | Illumina NextSeq | CP050212.1 | 6051927 | 1353744 | 22.4 | 60 |
| ECOLI_008 | NHP | train | PRJNA607650 | abyss | Illumina NextSeq | CP050197.1 | 5818100 | 1195966 | 20.6 | 58 |
| ECOLI_044 | NHP | train | PRJNA607650 | abyss | Illumina NextSeq | CP050206.1 | 5879432 | 1031356 | 17.5 | 58 |
| ECOLI_066 | NHP | test | PRJNA607650 | abyss | Illumina NextSeq | CP050220.1 | 5747079 | 948095 | 16.5 | 57 |
| ECOLI_077 | NHP | train | PRJNA607650 | abyss | Illumina NextSeq | CP050203.1 | 6042336 | 959077 | 15.9 | 60 |
| ECOLI_097 | NHP | train | PRJNA607650 | abyss | Illumina NextSeq | CP050199.1 | 5816894 | 861513 | 14.8 | 58 |
| ECOLI_093 | NHP | train | PRJNA607650 | abyss | Illumina NextSeq | CP050221.1 | 5707033 | 817413 | 14.3 | 57 |
| ECOLI_094 | NHP | train | PRJEB22252 | unknown | unknown | LR607331.1 | 5120867 | 311614 | 6.09 | 51 |
| ECOLI_016 | HP | train | PRJNA790696 | unicycler | Illumina HiSeq | CP091165.1 | 4887515 | 292255 | 5.98 | 48 |
| ECOLI_028 | NHP | train | PRJEB22252 | unknown | unknown | LR607328.1 | 5132864 | 207423 | 4.04 | 51 |
| ECOLI_059 | HP | train | PRJNA790696 | unicycler | Illumina HiSeq | CP091157.1 | 4677158 | 156010 | 3.34 | 46 |
| ECOLI_035 | NHP | train | PRJNA624897 | unicycler | Illumina MiSeq, Oxford Nanopore MiniION | CP054366.1 | 8859 | 157 | 1.77 | 0 |
| ECOLI_070 | NHP | train | PRJNA624897 | flye | Illumina MiSeq, Oxford Nanopore MiniION | CP053254.1 | 4060 | 47 | 1.16 | 0 |

## Fallback (GenBank) genomes

| sample_id | label | split |
|---|---|---|
| ECOLI_010 | HP | train |
| ECOLI_024 | HP | train |
| ECOLI_051 | HP | train |
| ECOLI_054 | HP | train |
| ECOLI_055 | HP | train |
| ECOLI_072 | HP | train |
| ECOLI_073 | NHP | train |
| ECOLI_089 | HP | train |
