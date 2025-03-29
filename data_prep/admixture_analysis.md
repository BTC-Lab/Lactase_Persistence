# Subsetting and Merging 1000 Genomes and UAE Cohort VCFs for Admixture Analysis  

## Overview  
This repository contains a workflow for identifying admixture data for the UAE cohort.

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
  ```bash
test
```
3. **Merge** the filtered 1000 Genomes and UAE Cohort VCFs.  
  ```bash
test
```
4. **Filter for SNPs only** to exclude other variant types.  
  ```bash
test
```
5. **Convert the merged VCF to PLINK format**.  
  ```bash
test
```
6. **Run admixture analysis** using population labels.  
  ```bash
test
```

## Usage  
Run the workflow using the provided script:  
```bash
chmod +x merge_admixture.sh
./merge_admixture.sh
