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

