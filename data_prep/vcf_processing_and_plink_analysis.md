## Lactose Intolerance Variant Analysis

### Overview  
This page contains scripts for extracting, normalizing, phasing, and analyzing genetic variants related to LCT and MCM6. The workflow includes VCF processing, PLINK analysis, and statistical & LD analysis.


## Prerequisites  
Ensure you have the following tools installed:  
- [bcftools](http://www.htslib.org/)  
- [Beagle](https://faculty.washington.edu/browning/beagle/b5_4.html)  
- [PLINK](https://www.cog-genomics.org/plink/)  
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
######Purpose:

*Compress and index the VCF file
*Normalize multi-allelic variants
*Convert missing genotypes to reference
*Fix ploidy issues

