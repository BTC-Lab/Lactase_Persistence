# Lactase_Persistence

# Subsetting and Merging 1000 Genomes and UAE Cohort VCFs for Admixture Analysis  

## Overview  
This repository contains a workflow for subsetting and merging variant call format (VCF) files from the 1000 Genomes Project and the UAE Cohort. The resulting dataset is formatted for admixture analysis using **PLINK** and **admixture32**.

## Requirements  
Ensure you have the following tools installed:  
- **bcftools** (for VCF processing)  
- **tabix** (for VCF indexing)  
- **PLINK** (for genotype data conversion)  
- **admixture32** (for admixture analysis)  

## Input Files  
- `1kGP.vcf.gz` – 1000 Genomes VCF file  
- `UAE_cohort.vcf.gz` – UAE Cohort VCF file  
- `popSNP_zero_based.bed` – BED file with population-specific SNPs (zero-based)  

## Workflow  
1. **Subset VCF files** using a set of population SNPs.  
2. **Merge** the filtered 1000 Genomes and UAE Cohort VCFs.  
3. **Filter for SNPs only** to exclude other variant types.  
4. **Convert the merged VCF to PLINK format**.  
5. **Run admixture analysis** using population labels.  

## Usage  
Run the workflow using the provided script:  
```bash
chmod +x admixture_code.sh
./admixture_code.sh
