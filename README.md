# Lactase Persistence in the UAE

This project investigates **Lactase Persistence in the UAE**, using genomic data to analyze population structure and variant distribution. This GitHub repository includes all scripts and commands used for the analysis.

## Repository Structure
/ ├── README.md # Main documentation ├── data_prep/ # Data preparation scripts │ ├── admixture_analysis.md # Initial admixture analysis steps │ ├── making_vcfs.md # Subsetting for lactose variants and VCF creation ├── analysis/ # Plotting and table scripts │ ├── plots_script.py # Script for generating plots │ ├── summary_tables.py # Script for generating summary tables

Copy
Edit
Markdown

## 1. Data Preparation

### Admixture Analysis
We began by performing **admixture analysis**, following the workflow detailed in **[data_prep/admixture_analysis.md](data_prep/admixture_analysis.md)**. This step identifies population structure and helps classify genomic components.

### Subsetting for Lactose Variants
Next, we extracted **lactose persistence-related variants** and created separate **VCF files for each population component** (European, African, etc.). The details of this process can be found in **[data_prep/making_vcfs.md](data_prep/making_vcfs.md)**.

## 2. Plot and Table Scripts

Scripts for generating visualizations and summary tables are located in the **analysis/** directory. These include:
- **Plots of allele frequencies** in different populations.
- **Tables summarizing variant distributions** across groups.

## Citation
If using this workflow, please cite:  
**Wohlers et al., 2020** – Population-specific variants from 12 studies.

## License
This project is licensed under the **MIT License**. See the [LICENSE](LICENSE) file for details.

