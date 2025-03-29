## Haploview Analysis Pipeline

### Overview  
This document outlines the steps for processing Linkage Disequilibrium (LD) analysis results and preparing data for visualization in Haploview.

## Prerequisites  
- PLINK
- Haploview

## Workflow  

## Step 1: Convert LD Files to CSV Format
```python
import pandas as pd
components = ['African','American','East_Asian','European','South_Asian']
for c in components:
    print(f"awk \'{{$1=$1; gsub(/ +/, \",\")}}1\' LD_r2_{c}_maf001.ld > LD_r2_{c}_maf001.csv")
```
Alternatively, manually run:
```bash
awk '{$1=$1; gsub(/ +/, ",")}1' LD_r2_African_maf001.ld > LD_r2_African_maf001.csv
awk '{$1=$1; gsub(/ +/, ",")}1' LD_r2_American_maf001.ld > LD_r2_American_maf001.csv
awk '{$1=$1; gsub(/ +/, ",")}1' LD_r2_East_Asian_maf001.ld > LD_r2_East_Asian_maf001.csv
awk '{$1=$1; gsub(/ +/, ",")}1' LD_r2_European_maf001.ld > LD_r2_European_maf001.csv
awk '{$1=$1; gsub(/ +/, ",")}1' LD_r2_South_Asian_maf001.ld > LD_r2_South_Asian_maf001.csv
```


## Step 2: Read LD Data and Extract Top 20 Associations
```python
import pandas as pd

components = ['African', 'American', 'East_Asian', 'European', 'South_Asian']
arrA = [135851073, 135851074, 135851076, 135851079, 135851080, 135851081, 135851175, 135851176, 135859184, 135840873]

dfs = []
for c in components:
    df = pd.read_csv(f"LD_r2_{c}_maf001.csv")
    df = df[df['BP_A'].isin(arrA) | df['BP_B'].isin(arrA)]
    df = df.sort_values("R2", ascending=False).reset_index().iloc[:20]
    dfs.append(df)



plink --allow-no-sex --make-bed --out lactose_european --vcf lactose.PGx_phased.european.vcf.gz
plink --allow-no-sex --recode --out lactose_european --vcf lactose.PGx_phased.european.vcf.gz
plink --file selected_haploview_African --recode HV --snps-only just-acgt --out selected_haploview_African
mv selected_haploview_African.chr-2.info selected_haploview_African.chr-2.original.info
awk '{ if ($1 == ".") $1 = "pos" $2; print }' selected_haploview_African.chr-2.original.info > selected_haploview_African.chr-2.info
