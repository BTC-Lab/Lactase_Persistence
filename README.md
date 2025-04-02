# Lactase Persistence in the UAE

This project investigates **Lactase Persistence in the UAE**, using genomic data to analyze population structure and variant distribution. This GitHub repository includes all scripts and commands used for the analysis and for generating visualizations and summary tables.

## Data Preparation and Analysis

### a. Admixture Analysis
We began by performing **admixture analysis**, following the workflow detailed in **[data_prep/admixture_analysis.md](data_prep/admixture_analysis.md)**. This step identifies population structure and helps classify genomic components.

### b. Variant Analysis
#### VCF processing
Next, we extracted **all variants**, including those related to **lactose persistence**, by normalizing and phasing variants within the _LCT_ and _MCM6_ genes, as well as those in the region between them. Additionally, we generated separate VCF files for each **population component (European (C1), South Asian (C2), South American (C3), African (C4), and East Asian (C5))** based on the admixture analysis from step a.

#### PLINK Analysis
We performed below analyses on the **VCF files** using **PLINK**, including:
- **Basic summary statistics** (allele frequencies, missingness, Hardy-Weinberg equilibrium).
- **Linkage Disequilibrium (LD) analysis** to examine variant correlations.

The details of this process can be found in **[data_prep/vcf_processing_and_plink_analysis.md](data_prep/vcf_processing_and_plink_analysis.md)**.

#### Variant annotation using VEP tool
Variants were annotated using VEP tool v113 by performming this code **[data_prep/VEP_command.sh](data_prep/VEP_command.sh)**.

### c. Haploview Analysis
We used **Haploview** to visualize **linkage disequilibrium (LD) patterns** in the **LCT and MCM6 region**. This analysis helps identify **haplotype blocks** and detect potential recombination hotspots, providing insights into the genetic structure of lactase persistence-related variants. Detailed steps can be found in **[data_prep/haploview_analysis.md](data_prep/haploview_analysis.md)**.

### d. Upset Plot Analysis
To explore the **overlap of lactase persistence-related variants** across different population components, we generated **Upset plots**. These plots were created for:
- **The entire VCF dataset**, showing the presence of LP variants across all samples.
- **VCFs subsetted by admixture components** (European (C1), South Asian (C2), South American (C3), African (C4), and East Asian (C5)) to compare variant distribution across populations.

The details of the above two processes can be found in **[data_prep/upset_plot.md](data_prep/upset_plot.md)**.
- **Combination Percentages for LP Variants**:
In addition to the Upset plot analysis, we calculated the **combination percentages of all lactose-related variants** against each **lactase persistence (LP) variant**. This step helps quantify how frequently specific LP variants co-occur with other genetic variants in the dataset, providing deeper insights into **genetic patterns related to lactase persistence**.
The workflow for calculating these percentages is documented in **[data_prep/combination_percentages.md](data_prep/combination_percentages.md)**.

### e. Figures
The codes used to generate the figures in the manuscript can be found in the **[Figures/](Figures/)** directory.

## Citation
If using this workflow, please cite:  
**Marzouka et al., 2025** – TO BE UPDATED.

