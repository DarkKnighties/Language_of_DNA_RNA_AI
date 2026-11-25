# Experiment 2 — Step 05: Dataset v2 feasibility (BacSpad, E. coli)

E. coli genomes with HP/NHP label: 691 (HP 608, NHP 83).

## Quality tiers (cumulative)

| tier | HP | NHP | projects_HP | projects_NHP | current_100_passing |
|---|---|---|---|---|---|
| T0_all | 608 | 83 | 188 | 15 | 91 |
| T1_has_assembly_accession | 527 | 82 | 167 | 14 | 84 |
| T2_checkm_compl>=99_contam<=2 | 500 | 69 | 161 | 13 | 72 |
| T3_single_chromosome | 499 | 69 | 160 | 13 | 72 |
| T4_contigs<=10 | 495 | 68 | 159 | 13 | 71 |

## Projects

- Projects with NHP: 15. Top 2 hold 67% of all NHP.
- Projects containing BOTH classes: 0 (0 genomes).

_None._

### Per-project caps

| tier | cap_per_project_per_class | HP | NHP | projects_contributing_NHP |
|---|---|---|---|---|
| T0_all | 1 | 188 | 15 | 15 |
| T0_all | 2 | 259 | 22 | 15 |
| T0_all | 3 | 306 | 26 | 15 |
| T0_all | 5 | 372 | 34 | 15 |
| T0_all | 10 | 473 | 47 | 15 |
| T2_checkm_compl>=99_contam<=2 | 1 | 161 | 13 | 13 |
| T2_checkm_compl>=99_contam<=2 | 2 | 219 | 19 | 13 |
| T2_checkm_compl>=99_contam<=2 | 3 | 254 | 23 | 13 |
| T2_checkm_compl>=99_contam<=2 | 5 | 305 | 31 | 13 |
| T2_checkm_compl>=99_contam<=2 | 10 | 382 | 40 | 13 |

## Lineage overlap (Achtman ST)

| tier | STs_with_both_classes | NHP_in_shared_STs | HP_in_shared_STs | NHP_with_unknown_ST | pairs_within_ST | pairs_within_ST_one_per_project |
|---|---|---|---|---|---|---|
| T0_all | 24 | 48 | 240 | 8 | 47 | 33 |
| T2_checkm_compl>=99_contam<=2 | 18 | 36 | 172 | 6 | 35 | 25 |
| T4_contigs<=10 | 18 | 36 | 170 | 5 | 35 | 25 |

Top STs containing both classes:

| mlst_st | HP | NHP |
|---|---|---|
| ST10 | 9 | 10 |
| ST95 | 17 | 7 |
| ST38 | 40 | 3 |
| ST69 | 21 | 3 |
| ST1193 | 10 | 3 |
| ST73 | 8 | 3 |
| ST648 | 10 | 2 |
| ST131 | 70 | 1 |
| ST410 | 24 | 1 |
| ST48 | 5 | 1 |
| ST58 | 5 | 1 |
| ST224 | 4 | 1 |
| ST156 | 3 | 1 |
| ST144 | 2 | 1 |
| ST657 | 2 | 1 |
| ST963 | 2 | 1 |
| ST1011 | 1 | 1 |
| ST14 | 1 | 1 |
| ST2279 | 1 | 1 |
| ST394 | 1 | 1 |

## Platforms

| platform_tech | HP | NHP |
|---|---|---|
| Illumina | 68 | 11 |
| Illumina+ONT | 109 | 56 |
| Illumina+PacBio | 56 | 1 |
| ONT | 138 | 9 |
| ONT+PacBio | 4 | 0 |
| PacBio | 217 | 4 |
| unknown | 16 | 2 |

| platform_raw | HP | NHP | total |
|---|---|---|---|
| PacBio | 128 | 3 | 131 |
| Oxford Nanopore MiniION | 64 | 7 | 71 |
| Illumina MiSeq, Oxford Nanopore MiniION | 0 | 45 | 45 |
| PacBio Sequel | 45 | 0 | 45 |
| PacBio RSII | 42 | 0 | 42 |
| Oxford Nanopore GridION | 40 | 1 | 41 |
| Illumina HiSeq | 23 | 0 | 23 |
| Illumina NextSeq | 11 | 11 | 22 |
| unknown | 16 | 2 | 18 |
| Illumina MiSeq | 15 | 0 | 15 |
| Oxford Nanopore | 11 | 0 | 11 |
| Illumina NovaSeq; Oxford Nanopore MiniION | 11 | 0 | 11 |
| IonTorrent | 10 | 0 | 10 |
| Illumina MiSeq;Oxford Nanopore MinION | 10 | 0 | 10 |
| Illumina NextSeq, ONT MinION | 10 | 0 | 10 |
