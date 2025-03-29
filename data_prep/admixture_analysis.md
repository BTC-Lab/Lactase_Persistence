## Subsetting and Merging 1000 Genomes and UAE Cohort VCFs for Admixture Analysis  

### Overview  
This repository contains a workflow for identifying admixture data for the UAE cohort.

### Requirements  
Ensure you have the following tools installed:  
- **bcftools** (for VCF processing)  
- **tabix** (for VCF indexing)  
- **PLINK** (for genotype data conversion)  
- **admixture32** (for admixture analysis)  

### Input Files  
- `1kGP.vcf.gz` – 1000 Genomes VCF file  
- `UAE_cohort.vcf.gz` – UAE Cohort VCF file  
- `popSNP_zero_based.bed` – BED file with population-specific SNPs (zero-based)  

### Workflow  
1. **Subset VCF files** using a set of population SNPs.
2. **Merge** the filtered 1000 Genomes and UAE Cohort VCFs.  
3. **Filter for SNPs only** to exclude other variant types.  
4. **Convert the merged VCF to PLINK format**.  
5. **Run admixture analysis** using population labels.  

### Script
```bash
#!/bin/bash

# Workflow for Subsetting and Merging 1000 Genomes and UAE Cohort VCFs for Admixture Analysis
# Tools required: bcftools, tabix, plink, admixture32

# Input files
input_1000G_vcf="1kGP.vcf.gz"  # 1000 Genomes VCF
input_UAE_vcf="UAE_cohort.vcf.gz"  # UAE cohort VCF
bed_file="popSNP_zero_based.bed"  # BED file with population SNPs (zero-based coordinates)

# Step 1: Subset 1000 Genomes VCF to Population SNPs
bcftools view --threads 4 --regions-file "$bed_file" --output-type z --output 1kGP_popSNPs.vcf.gz "$input_1000G_vcf"
tabix 1kGP_popSNPs.vcf.gz

# Step 2: Subset UAE Cohort VCF to Population SNPs
bcftools view --threads 4 --regions-file "$bed_file" --output-type z --output UAE_popSNPs.vcf.gz "$input_UAE_vcf"
tabix UAE_popSNPs.vcf.gz

# Step 3: Merge 1000 Genomes and UAE Cohort VCFs
bcftools merge --missing-to-ref 1kGP_popSNPs.vcf.gz UAE_popSNPs.vcf.gz --output-type z -o merged_1kGP_UAE_no_missing.vcf.gz
tabix merged_1kGP_UAE_no_missing.vcf.gz

# Step 4: Filter for SNPs only
bcftools view -v snps merged_1kGP_UAE_no_missing.vcf.gz -O z -o merged_1kGP_UAE_no_missing_SNPs.vcf.gz
tabix merged_1kGP_UAE_no_missing_SNPs.vcf.gz

# Step 5: Convert VCF to PLINK Format
plink --vcf merged_1kGP_UAE_no_missing_SNPs.vcf.gz --make-bed --out admixture_input --double-id

# Step 6: Run Admixture Analysis
# Ensure admixture_input.pop is located in the same directory as admixture_input.bed
admixture32 --seed=16341 --supervised admixture_input.bed 5

# End of script
```

## Usage  
Run the workflow using the provided script:  
```bash
chmod +x merge_admixture.sh
./merge_admixture.sh
