## Lactose Intolerance Variant Analysis

### Overview  
This page contains scripts for extracting, normalizing, phasing, and analyzing genetic variants related to LCT and MCM6. The workflow includes VCF processing, PLINK analysis, and statistical & LD analysis.


## Prerequisites  
Ensure you have the following tools installed:  
- bcftools
- Beagle
- PLINK
- `bgzip`, `awk`, and `java`  

## Workflow  

### 1. **Extract and Normalize Variants**  
```bash
bgzip lactose.vcf  
bcftools index lactose.vcf.gz  
bcftools norm --force --multiallelics +any -c ws -f References/hg38.fa lactose.vcf.gz | bgzip > lactose.norm.vcf.gz  
bcftools +missing2ref lactose.norm.vcf.gz -- -p | bcftools +fixploidy - -- -f 2 | bgzip > lactose.norm.fixed.vcf.gz  
bcftools index lactose.norm.fixed.vcf.gz  
```
**Purpose:**
- Compress and index the VCF file  
- Normalize multi-allelic variants  
- Convert missing genotypes to reference  
- Fix ploidy issues  

### 2. **Genotype Phasing with Beagle**  
```bash
java -Xmx500g -jar beagle.jar gt=lactose.norm.fixed.vcf.gz out=lactose.PGx_phased  
bcftools index lactose.PGx_phased.vcf.gz  
# split multiallelic sites (joined for Beagle) back into biallelic records for the downstream steps
bcftools norm -m -any lactose.PGx_phased.vcf.gz | bgzip > lactose.PGx_phased.split.vcf.gz && mv lactose.PGx_phased.split.vcf.gz lactose.PGx_phased.vcf.gz  
bcftools index -f lactose.PGx_phased.vcf.gz  
```
**Purpose:**
- Phase the genotypes for downstream analysis

### 3. **PLINK File Conversion & Preprocessing**  
```bash
plink --allow-no-sex --make-bed --out lactose --vcf lactose.PGx_phased.vcf.gz  
plink --allow-no-sex --recode --out lactose --vcf lactose.PGx_phased.vcf.gz
mv lactose.bim lactose.original.bim  
awk '{ if ($2 == ".") $2 = "pos" $4; print }' lactose.original.bim > lactose.bim  
plink --allow-no-sex --bfile lactose --update-sex sex.txt --make-bed --out lactose.updated

```
**Purpose:**
- Convert phased VCF to PLINK format
- Assign position-based SNP IDs
- Update sample sex information

### 4. **Statistical Analysis**  
```bash
plink --allow-no-sex --bfile ../data/lactose.updated --freq --out stats/freq_stat --within ../data/pop.phe  
plink --allow-no-sex --bfile ../data/lactose.updated --freq --out stats/freq_stat  
```
**Purpose:**
- Compute allele frequencies overall and within population groups

### 5. **Linkage Disequilibrium (LD) Analysis**  
```bash
plink --allow-no-sex --bfile ../data/lactose.updated --r2 --ld-window-kb 999999999 --ld-window 9999999 --ld-window-r2 0 --maf 0.001 --out ld/LD_r2_maf001  
plink --allow-no-sex --bfile ../data/lactose.updated --r --ld-window-kb 999999999 --ld-window 9999999 --ld-window-r2 0 --maf 0.001 --out ld/LD_r_maf001  
```
**Purpose:**
- Calculate pairwise LD (r²) for SNPs with minor allele frequency (MAF) ≥ 0.001
- Calculate pairwise LD (r) for SNPs with MAF ≥ 0.001

### 6. **Repeat Steps 3-5 for Admixture Components**  
#### Subset the VCF for each component, and repeat steps 3-5 for subsetted VCF. Example shown below for European component.
#### Note: bcftools automatically re-calculates the allele frequency (AF) after subsetting samples

```bash
bcftools view -S european_samples.txt lactose.PGx_phased.vcf.gz  | bgzip > lactose.PGx_phased.european.vcf.gz
bcftools index lactose.PGx_phased.european.vcf.gz

plink --allow-no-sex --make-bed --out lactose_european --vcf lactose.PGx_phased.european.vcf.gz
plink --allow-no-sex --recode --out lactose_european --vcf lactose.PGx_phased.european.vcf.gz
mv lactose_european.bim lactose_european.original.bim  
awk '{ if ($2 == ".") $2 = "pos" $4; print }' lactose_european.original.bim > lactose_european.bim  
plink --allow-no-sex --bfile lactose_european --update-sex sex.txt --make-bed --out lactose_european.updated  

plink --allow-no-sex --bfile lactose_european.updated --r2 --ld-window-kb 999999999 --ld-window 9999999 --ld-window-r2 0 --maf 0.001 --out ld/LD_r2_european_maf001 
plink --allow-no-sex --bfile lactose_european.updated --r --ld-window-kb 999999999 --ld-window 9999999 --ld-window-r2 0 --maf 0.001 --out ld/LD_r_european_maf001

```
