# Lactase-persistence variants in 43,608 Emirati genomes: analyses of summary statistics

Code to reproduce the figures and the derived tables of

> Allele-frequency landscape of lactase-persistence-associated *LCT*/*MCM6* variants in 43,608 Emirati genomes. *iScience* (2026).

## Quick start

Everything here runs on published, aggregate tables: the Supplemental Tables of the paper and one
Supplementary Table of Mousa et al. (2025).

```bash
pip install -r requirements.txt
# put the input files in data/ (see data/README.md)
bash run_all.sh          # or: PYTHON=python bash run_all.sh
```

`run_all.sh` runs the four scripts in order (about 3-4 minutes on a laptop; Figure 4A, which draws one bar per
participant, takes most of this time):

| Script | What it does | Output |
|---|---|---|
| `scripts/01_derived_tables.py` | Recomputes Tables 1-3 and every derived column of Tables S3, S5, S9, S10, S11, S13, S14 and S16 | `outputs/tables/*.csv` |
| `scripts/02_figures.py` | Draws Figures 1, 2, 4, 5 and S1, S3, S4 (PNG and PDF) | `outputs/figures/` |
| `scripts/03_check.py` | Compares every recomputed column with the published Supplemental Tables | `outputs/check_report.txt` |
| `scripts/04_graphical_abstract.py` | Draws the graphical abstract (PNG, PDF and 300-dpi TIFF) | `outputs/figures/Graphical_abstract.*` |

Single figures can be drawn with, for example, `python3 scripts/02_figures.py 4 S3`. On Windows, run the four scripts with `python` in order, or run `run_all.sh` from Git Bash or WSL.

## What is computed from what

| Output | Inputs | Method |
|---|---|---|
| Table 1, Table S3 | Table S3 genotype counts | AF = (Het + 2 Hom)/87,216; 95% Wilson CI; HWE expectation, F = 1 - Hobs/Hexp, χ² test (1 df); CI with variance inflated by (1 + F) + 4Σφ/N, using the KING pairs reported by Mousa et al. (333 duplicate/MZ, φ = 0.5; 5,607 parent-offspring and 13,113 full-sibling pairs, φ = 0.25) |
| Table 2 | Tables S3, S7, S8 | r² from S7 (computed with PLINK v1.9 as the genotype correlation; see Methods); D′ values were computed with Haploview from individual-level genotypes (see Methods) and are not recomputed here; haplotype frequency bounds from allele counts (S3) and co-carriage fractions (S8), since phase is unavailable |
| Table 3, Table S9 | Table S9 allele counts per component, Table S6 | Component AFs with Wilson CIs; F_ST among components (size-weighted variance / p̄(1 - p̄)); F_within = (F_IT - F_ST)/(1 - F_ST); within-component F from non-carrier proportions (S6) for AF > 1% |
| Table S5 | Tables S6, S9 | Carriers of each allele set per component; observed co-carriers of -13915G and -13910T vs two expectations: independence (a·b/N) and never on the same haplotype (2N·pG·pT) |
| Table S10 | Table S10 counts of individuals with ROH | Percentages, Wilson CIs, two-proportion z-test |
| Table S11 | Mousa et al. Supplementary Table 10; Table S9 | Summary of per-participant ADMIXTURE proportions by largest component; bounded least-squares deconvolution of component AFs (weights √n; 1,000 binomial bootstrap replicates, seed 1) |
| Table S13 | Table S13 AFs and chromosome numbers; Table S3 | Wilson CIs; Fisher's exact test against the UAE allele counts |
| Table S14 | Tables S8, S14 (allele counts) | Carrier numbers from the co-detection fractions (smallest integer denominator), confirmed as the only value compatible with the allele count (carriers ≤ AC ≤ 2 × carriers); AF, heterozygous and homozygous counts |
| Table S16 | Table S16 positions | Distance from chr2:135,837,166 compared with the legacy name |
| Figure 1 | Table S3, `data/ensembl_exons_GRCh38.json` | Locus map with the nine reported LP positions |
| Figure 2 | Tables S5, S6, S9 | Carriers, number of alleles per person, allele combinations, co-carriage |
| Figure 4 | Mousa et al. Supplementary Table 10; Tables S9, S11 | Ancestry proportions, AF by component, deconvolution |
| Figure 5 | Tables S3, S9, S13 | Regional comparison of -13915G and -13910T |
| Figure S1 | Table S10, exon coordinates | ROH by 10-kb window, UAE vs 1000 Genomes |
| Figure S3 | Table S6 | Allele combinations by component |
| Figure S4 | Table S16; GRCh38 reference sequence chr2:135,840,863-135,840,885 (written in the script) | Legacy name vs GRCh38 position of rs55660827 |
| Graphical abstract | Tables S3, S6, S9, S13; Mousa et al. Supplementary Table 10; `data/naturalearth_region.json` | AFs of -13915G and -13910T, carriers of ≥1 functional allele, ancestry strip and AF in the two largest groups, -13915G in the region (ranges where a country has several samples; Levant = Palestine, Syria, Lebanon) |

Figure 3 and Figure S2 are Haploview LD plots made from individual-level genotypes inside the Emirati Genome
Program environment; they cannot be redrawn from summary tables and are not produced here. Table 4 lists
variants with their automated GeneBe classification (Table S15) and is not a computed table.

## Preprocessing

The steps used to produce the summary tables from the individual-level genotypes (region extraction,
normalization, phasing, annotation, LD, ancestry and allele combinations) are documented in `preprocessing/`.
They ran inside the Emirati Genome Program environment and cannot be run from this repository.

## Checking the results

`scripts/03_check.py` compares 94 recomputed columns with the published Supplemental Tables and exits with a
non-zero code if any differ beyond rounding. Expected output ends with:

```
94 of 94 column checks passed.
```

## Repository layout

```
data/       inputs (see data/README.md); only the exon coordinates and map outlines are bundled
src/        lp_common.py: constants, loaders, Wilson interval
scripts/    01_derived_tables.py, 02_figures.py, 03_check.py, 04_graphical_abstract.py
preprocessing/  processing steps run on individual-level data in the EGP environment (documentation only, not run here)
outputs/    created by the scripts (tables, figures, cache, check report)
```

Tested with Python 3.10 and 3.13 (pandas 2.2-3.0, NumPy 2.2-2.5, SciPy 1.15-1.18, Matplotlib 3.10-3.11,
openpyxl 3.1); older versions allowed by requirements.txt have not been tested.

## Citation

If you use this code, please cite the paper above and Mousa et al. (2025) for the ancestry and relatedness data.
