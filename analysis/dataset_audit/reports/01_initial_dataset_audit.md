# BacSPaD Preliminary Dataset Audit

## 1. Dataset

- Source file: `data/raw/bacspad/Genomes_labeled.csv`
- Number of genomes: **6,039**
- Number of columns: **89**

## 2. Class distribution

| Label | Count | Percentage |
|---|---:|---:|
| HP | 5,502 | 91.11% |
| NHP | 490 | 8.11% |
| nan | 47 | 0.78% |

## 3. Taxonomic diversity

- Unique species: **535**
- Unique genera: **192**
- Unique families: **95**

## 4. Species containing both classes

Number of species containing both HP and NHP genomes: **49**

These species are potentially useful for constructing taxonomically controlled experiments.

## 5. Genera containing both classes

Number of genera containing both HP and NHP genomes: **41**

These genera may provide useful candidates for controlled pathogenicity experiments.

## 6. GC content

- **HP**: mean=50.973, median=51.949, std=11.858
- **NHP**: mean=46.823, median=46.549, std=9.630

## 7. Genome length

- **HP**: mean=4137192.6, median=4273600.0, std=1518867.3
- **NHP**: mean=3762891.8, median=3284789.0, std=1451536.3

## 8. Numeric metadata conversion

- `gc_content`: 5,977 numeric values; 6 non-convertible non-missing values.
- `genome_length`: 5,977 numeric values; 4 non-convertible non-missing values.
- `checkm_compl_final`: 5,977 numeric values; 0 non-convertible non-missing values.
- `checkm_contam_final`: 5,977 numeric values; 0 non-convertible non-missing values.

## 9. Data completeness

The complete missing-value table is stored in `tables/missing_values.csv`.

## 10. Important interpretation

This report is a dataset audit, not an ML result. It should be used to identify class imbalance, taxonomic structure, and potential confounders before selecting the pilot genomes or training classifiers.

## 11. Generated artifacts

- `tables/` — numerical summaries and distributions
- `figures/` — dataset audit plots
- `reports/` — human-readable analysis reports
