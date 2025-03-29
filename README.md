# Lactase Persistence in the UAE

This project investigates **Lactase Persistence in the UAE**, using genomic data to analyze population structure and variant distribution. This GitHub repository includes all scripts and commands used for the analysis and for generating visualizations and summary tables.

## Data Preparation and Analysis

### a. Admixture Analysis
We began by performing **admixture analysis**, following the workflow detailed in **[data_prep/admixture_analysis.md](data_prep/admixture_analysis.md)**. This step identifies population structure and helps classify genomic components.

### b. Lactose Intolerance Variant Analysis
#### VCF processing
Next, we extracted **lactose persistence-related variants** by extracting, normalizing, and phasing the variants in the LCT gene, MCM6 gene, and all variants between them. We also created separate **VCF files for each population component** (European, African, South Asian, East Asian, American) using the admixture analysis from step a. 
#### PLINK Analysis
We performed below analyses on the **VCF files** using **PLINK**, including:
- **Basic summary statistics** (allele frequencies, missingness, Hardy-Weinberg equilibrium).
- **Linkage Disequilibrium (LD) analysis** to examine variant correlations.

The details of this process can be found in **[data_prep/vcf_processing_and_plink_analysis.md](data_prep/vcf_processing_and_plink_analysis.md)**.

### c. Haploview Analysis
The details of this process can be found in **[data_prep/haploview_analysis.md](data_prep/haploview_analysis.md)**.


## Citation
If using this workflow, please cite:  
**Marzouka et al., 2025** – TO BE UPDATED.

