# Preprocessing steps (documentation only)

These files record the processing steps that were run on the individual-level genotypes inside the
Emirati Genome Program (EGP) environment. They are provided for transparency and are **not meant to be run**
from this repository: the input VCF files are not public. The scripts in `scripts/` check and reproduce the
specified results derived from the summary tables (see the main README). Processing steps that require
individual-level genotypes, including those used for the Haploview plots, cannot be reproduced from these
tables alone.

| File | Step |
|---|---|
| `vcf_processing_and_plink_analysis.md` | Extraction of the LCT-MCM6 region, normalization with BCFtools (missing genotypes set to the reference allele), statistical phasing with Beagle, PLINK conversion, allele frequencies and LD (r²) overall and per ancestry component |
| `VEP_command.sh` | Variant annotation with Ensembl VEP |
| `admixture_analysis.md` | Merging with 1000 Genomes and supervised ADMIXTURE (sites absent from an input were treated as reference genotypes during merging, `--missing-to-ref`) |
| `haploview_analysis.md` | Selection of the top 20 LD pairs involving LP positions and preparation of the Haploview inputs, shown per ancestry component (Figure S2); Figure 3 was prepared in the same way for the whole cohort |
| `combination_percentages.md` | Co-detection fractions (Table S8) |
| `upset_plot.md` | Allele combinations per participant (Table S6) |

Notes:
- The ancestry components carry their 1000 Genomes proxy names in this code (European, American,
  South Asian, African, East Asian). In the paper they are labelled Arabian I, Arabian II, Eurasian,
  African and East Asian, following Mousa et al. (2025).
- Genotypes were phased with Beagle during processing; Table 2 reports bounds on haplotype frequencies
  derived from the summary tables.
- Because missing genotypes were set to the reference allele, the allele number is 87,216 at every site.
- Multiallelic sites were joined for phasing with Beagle (`-m +any`) and split back afterwards (`-m -any`).
  Each analysed record is therefore biallelic (one record per alternative allele), so second alternative alleles at the
  same position (for example -13915C and -14010A) are counted separately in Tables S6 and S8.
