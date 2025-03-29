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
