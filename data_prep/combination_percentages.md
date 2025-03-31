## Combination Percentages Calculation

This script calculates the percentage of samples carrying each lactase persistence (LP) variant in combination with other variants.

### Requirements
Ensure you have the required Python libraries installed.

### Steps:

1. **Extract Sample Lists**
   - Reads `all_variants.txt` to extract variant positions.
   - Iterates through the VCF files to identify samples carrying heterozygous or homozygous alternative alleles.
   - Saves the sample lists to the `sample_list/` directory.

2. **Calculate Combination Percentages**
   - Reads all sample lists in `sample_list/`.
   - Computes the percentage of samples carrying each LP variant alongside other variants.
   - Saves the results to `combinations_percentage.csv`.

### Code:

```python
import pandas as pd
import os

# Step 1: Extract Sample Lists
df_all = pd.read_table("all_variants.txt", header=None)
 
for v in df_all[1]:
    vv = v
    v = "chr2_" + str(v)
    df = pd.read_csv("VCFs/"+v+".vcf", comment='#', sep='\t', header=None)
    
    for i in range(0, len(df)):
        df_tmp = df.iloc[i:i+1]
        df_tmp = df_tmp.drop(axis=1, columns=[2,5,6,7,8])
 
        currentv = "chr2_" + str(df_tmp[1].values[0]) + '_' + str(df_tmp[3].values[0]) + '_' + str(df_tmp[4].values[0])
        df_tmp = df_tmp.drop(axis=1, columns=[0,1,3,4])
        
        condition_df = (df_tmp == '0|1') | (df_tmp == '1|0') | (df_tmp == '1|1')
        valid_samples = df_tmp.columns[condition_df.all()]
        valid_samples = valid_samples.tolist()
        
        with open(f"sample_list/{currentv}.txt", 'w') as file:
            for item in valid_samples:
                file.write(f"{item}\n")

# Step 2: Calculate Combination Percentages
LP_variants = ['chr2_135851073_G_C','chr2_135851076_G_A','chr2_135851079_A_G','chr2_135851080_C_T',
               'chr2_135851081_A_C','chr2_135851081_A_G','chr2_135851175_A_C','chr2_135851176_C_G',
               'chr2_135851176_C_T','chr2_135859184_C_T','chr2_135840873_A_G']
 
files = [f for f in os.listdir("sample_list/") if os.path.isfile(os.path.join("sample_list/", f))]
 
with open("combinations_percentage.csv", "w") as out:
    out.write("variants,")
    out.write(",".join(LP_variants) + "\n")
 
    for f in files:
        v = f.replace(".txt", "")
        v1 = pd.read_table(f"sample_list/{f}", header=None)
        out.write(str(v) + ",")
 
        for lp in LP_variants:
            LP1 = pd.read_table(f"sample_list/{lp}.txt", header=None)
            percentage = len(set(LP1[0]).intersection(v1[0])) / len(v1)
            out.write(str(percentage) + ",")
        out.write("\n")
```

### Output
The script generates `combinations_percentage.csv`, containing the percentage of samples carrying each LP variant in combination with other variants.

