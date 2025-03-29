## Haploview Analysis Pipeline

### Overview  
This document outlines the steps for processing Linkage Disequilibrium (LD) analysis results and preparing data for visualization in Haploview.

## Prerequisites  
- PLINK
- Haploview
- Python (optional)

## Workflow  

## Step 1: Convert LD Files to CSV Format
```python
import pandas as pd
components = ['African','American','East_Asian','European','South_Asian']
for c in components:
    print(f"awk \'{{$1=$1; gsub(/ +/, \",\")}}1\' LD_r2_{c}_maf001.ld > LD_r2_{c}_maf001.csv")
```
To run in the terminal:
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
LD_variants = [value for df in dfs for value in df[["BP_A", "BP_B"]].values.flatten()]
print(len(LD_variants))
LD_variants = set(LD_variants)
len(LD_variants)
```

## Step 3: Add LP Variants
```python
df = pd.DataFrame(columns=['pos', 'posname', 'ref', 'alt'])
df.loc[len(df)] = [135851073, 'pos135851073', 'G', 'C']
df.loc[len(df)] = [135851074, 'pos135851074', 'G', 'A']
df.loc[len(df)] = [135851076, 'pos135851076', 'G', 'A']
df.loc[len(df)] = [135851079, 'pos135851079', 'A', 'G']
df.loc[len(df)] = [135851080, 'pos135851080', 'C', 'T']
df.loc[len(df)] = [135851081, 'pos135851081', 'A', 'C']
df.loc[len(df)] = [135851175, 'pos135851175', 'A', 'C']
df.loc[len(df)] = [135851176, 'pos135851176', 'C', 'G']
df.loc[len(df)] = [135859184, 'pos135859184', 'C', 'T']
df.loc[len(df)] = [135840873, 'pos135840873', 'A', 'G']
len(df)
```

## Step 4: Extract Variants from VCF Files 
```python
for c in components:
    count = 0
    for index, row in df.iterrows():
        print(f"bcftools view -r chr2:{row[0]} -i \'REF=\"{row[2]}\" && ALT=\"{row[3]}\"\' lactose.PGx_phased.{c}.vcf.gz > tmp.{count}.vcf")
        count += 1
    for pos in LD_variants:
        if pos not in df['pos'].values:
            print(f"bcftools view -r chr2:{pos} lactose.PGx_phased.{c}.vcf.gz > tmp.{count}.vcf")
            count += 1
    print(f"bcftools concat -o selected_haploview_{c}_top20.vcf tmp.*")
    print(f"bgzip selected_haploview_{c}_top20.vcf")
    print("rm -f tmp*")
```
**Example for African component**
```bash
bcftools view -r chr2:135851073 -i 'REF="G" && ALT="C"' lactose_African.biallelic.vcf.gz > tmp.0.vcf
bcftools view -r chr2:135851074 -i 'REF="G" && ALT="A"' lactose_African.biallelic.vcf.gz > tmp.1.vcf
---
---
bcftools view -r chr2:135832757 lactose_African.biallelic.vcf.gz > tmp.20.vcf
bcftools concat -o selected_haploview_African_top20.vcf tmp.*
bgzip selected_haploview_African_top20.vcf
rm -f tmp*
```

## Step 5: Convert VCF to PLINK Format
```python
for c in components:
    print(f"plink --vcf selected_haploview_{c}_top20.vcf.gz --recode --out selected_haploview_{c}_top20")
    print(f"plink --vcf selected_haploview_{c}_top20.vcf.gz --make-bed --out selected_haploview_{c}_top20")
    print(f"plink --file selected_haploview_{c}_top20 --recode HV --snps-only just-acgt --out selected_haploview_{c}_top20")
    print(f"mv selected_haploview_{c}_top20.chr-2.info selected_haploview_{c}_top20.chr-2.original.info")
    print(f"awk \'{{ if ($1 == \".\") $1 = \"pos\" $2; print }}\' selected_haploview_{c}_top20.chr-2.original.info > selected_haploview_{c}_top20.chr-2.info")
    # print(f"")
```
**Example for African component**
```bash
plink --vcf selected_haploview_African_top20.vcf.gz --recode --out selected_haploview_African_top20
plink --vcf selected_haploview_African_top20.vcf.gz --make-bed --out selected_haploview_African_top20
plink --file selected_haploview_African_top20 --recode HV --snps-only just-acgt --out selected_haploview_African_top20
mv selected_haploview_African_top20.chr-2.info selected_haploview_African_top20.chr-2.original.info
awk '{ if ($1 == ".") $1 = "pos" $2; print }' selected_haploview_African_top20.chr-2.original.info > selected_haploview_African_top20.chr-2.info
```

## Step 6: Rename LP variants and Specify LP variants to color them in haploview plot
```python
for c in components:
    print(f"mv selected_haploview_{c}_top20.chr-2.info selected_haploview_{c}_top20.chr-2.info.tmp")    
    print(f"cat selected_haploview_{c}_top20.chr-2.info.tmp | sed 's/pos135851073/LCT-13907C>G/g' | sed 's/pos135851074/LCT-13908G>A/g' | sed 's/pos135851076/LCT-13910C>T/g' | sed 's/pos135851079/LCT-13913A>G/g' | sed 's/pos135851080/LCT-13914G>A/g'" +
          f" | sed 's/pos135851081/LCT-13915T>G/g' | sed 's/pos135851175/LCT-14009T>G/g' | sed 's/pos135851176/LCT-14010G>C/g' | sed 's/pos135859184/LCT-22018G>A/g' | sed 's/pos135840873/LCT-3712T>C/g' > selected_haploview_{c}_top20.chr-2.info")

for c in components:
    print(f"mv selected_haploview_{c}_top20.chr-2.info selected_haploview_{c}_top20.chr-2.info.tmp")
    print(f"cat selected_haploview_{c}_top20.chr-2.info.tmp | awk \'{{if ($1 ~ /^LCT/) $3=\"CODING_SNP\"; print}}\' > selected_haploview_{c}_top20.chr-2.info")
```
**Example for African component**
```bash
mv selected_haploview_African_top20.chr-2.info selected_haploview_African_top20.chr-2.info.tmp
cat selected_haploview_African_top20.chr-2.info.tmp | sed 's/pos135851073/LCT-13907C>G/g' | sed 's/pos135851074/LCT-13908G>A/g' | sed 's/pos135851076/LCT-13910C>T/g' | sed 's/pos135851079/LCT-13913A>G/g' | sed 's/pos135851080/LCT-13914G>A/g' | sed 's/pos135851081/LCT-13915T>G/g' | sed 's/pos135851175/LCT-14009T>G/g' | sed 's/pos135851176/LCT-14010G>C/g' | sed 's/pos135859184/LCT-22018G>A/g' | sed 's/pos135840873/LCT-3712T>C/g' > selected_haploview_African_top20.chr-2.info

mv selected_haploview_African_top20.chr-2.info selected_haploview_African_top20.chr-2.info.tmp
cat selected_haploview_African_top20.chr-2.info.tmp | awk '{if ($1 ~ /^LCT/) $3="CODING_SNP"; print}' > selected_haploview_African_top20.chr-2.info
```

## Step 7: Run Haploview
```python
for c in components:
    print(f"time java -jar haploview-4.2-1/Haploview.jar -nogui -memory 20000 -pedfile selected_haploview_{c}_top20.chr-2.ped -info selected_haploview_{c}_top20.chr-2.info -skipcheck -blockoutput -svg")    
```

**Example for African component**
```bash
time java -jar /opt/conda/envs/haploview/share/haploview-4.2-1/Haploview.jar -nogui -memory 20000 -pedfile selected_haploview_African_top20.chr-2.ped -info selected_haploview_African_top20.chr-2.info -skipcheck -blockoutput -svg
```
