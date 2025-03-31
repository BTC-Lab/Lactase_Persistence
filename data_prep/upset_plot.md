# Lactose Intolerance Variant Analysis

## Overview

This project analyzes lactose intolerance-related variants using VCF files. The workflow includes separating individual variants, concatenating key variants, identifying unique genotype (GT) patterns, and applying the analysis across different population components. It also includes pyplot code at the end to create the upset plot visualization. 

## Workflow

### 1. Separating Variants into Individual VCF Files

Each variant from the lactose VCF was saved separately into the `VCFs/` folder. This is using 
```bash
bcftools view -r <chr>:<pos> lactose.PGx_phased.vcf.gz > VCFs/<chr>_<pos>.vcf
```

### 2. Concatenating Lactase Persistence (LP) Variants

We concatenated the key lactase persistence (LP) variants into a single VCF file:

```bash
bcftools concat vcfs/chr2_135851073.vcf vcfs/chr2_135851076.vcf vcfs/chr2_135851079.vcf vcfs/chr2_135851080.vcf vcfs/chr2_135851081.vcf vcfs/chr2_135851081.vcf vcfs/chr2_135851175.vcf vcfs/chr2_135851176.vcf vcfs/chr2_135851176.vcf vcfs/chr2_135859184.vcf vcfs/chr2_135840873.vcf > LP_vcf.vcf
```

### 3. Identifying Unique GT Patterns in the Cohort

We processed the VCF to find unique GT patterns across the cohort.

```python
import pandas as pd

df = pd.read_csv("HET_HOM/LP_vcf.vcf", comment='#', sep='\t', header=None)
df = df.drop_duplicates().reset_index()

# Convert genotypes to binary representation
df = df.replace({'0|0': 0, '0|1': 1, '1|1': 1, '1|0': 1})

# Drop unnecessary columns
df = df.drop(axis=1, columns=['index', 2, 5, 6, 7, 8])
df['variant'] = df[0].astype(str) + "_" + df[1].astype(str) + "_" + df[3].astype(str) + "_" + df[4].astype(str)

df.to_csv("HET_HOM/matrix_upset_all.csv", index=False)
```

We then transformed the data and counted occurrences of each unique pattern:

```python
df_all = pd.read_csv("HET_HOM/matrix_upset_all.csv")
df_all.index = df_all['variant']
df_all = df_all.drop(columns=['0', '1', '3', '4', 'variant'])

df_subset = df_all.T.drop_duplicates().T
df_all = df_all.T
df_subset = df_subset.T

match_counts = df_subset.apply(lambda row: (df_all == row).all(axis=1).sum(), axis=1)

result = pd.DataFrame({'df_subset_row_index': df_subset.index, 'match_count': match_counts})
final = result[result['match_count'] > 0]

# Extract variants for upset plot
v_pair = []
for ind in final['df_subset_row_index']:
    tmp = [v for v in df_all.T[df_all.T[str(ind)] == 1].index.values]
    v_pair.append(tmp)

final['variants'] = v_pair
final.to_csv("for_upset_plot_all.csv", index=False)
```

### 4. Repeating the Analysis for Each Population Component

We applied the same process for each ancestry component:

```python
components = ['African', 'American', 'East_Asian', 'European', 'South_Asian']

for comp in components:
    df = pd.read_csv(f"HET_HOM/LP_vcf_{comp}.vcf", comment='#', sep='\t', header=None)
    df = df.drop_duplicates().reset_index()
    df = df.replace({'0|0': 0, '0|1': 1, '1|1': 1, '1|0': 1})
    df = df.drop(axis=1, columns=['index', 2, 5, 6, 7, 8])
    df['variant'] = df[0].astype(str) + "_" + df[1].astype(str) + "_" + df[3].astype(str) + "_" + df[4].astype(str)

    df_all = df
    df_all.index = df_all['variant']
    df_all = df_all.drop(columns=[0, 1, 3, 4, 'variant'])

    df_subset = df_all.T.drop_duplicates().T
    df_all = df_all.T
    df_subset = df_subset.T

    match_counts = df_subset.apply(lambda row: (df_all == row).all(axis=1).sum(), axis=1)
    result = pd.DataFrame({'df_subset_row_index': df_subset.index, 'match_count': match_counts})
    final = result[result['match_count'] > 0]

    # Extract variants
    v_pair = []
    for ind in final['df_subset_row_index']:
        tmp = [v for v in df_all.T[df_all.T[ind] == 1].index.values]
        v_pair.append(tmp)

    final['variants'] = v_pair
    final.to_csv(f"for_upset_plot_{comp}.csv", index=False)
```

## 5. Generating UpSet Plots

To visualize the combinations of lactase persistence variants, we generate an UpSet plot using `upsetplot`.

### Requirements

Install the required Python packages:

```bash
pip install pandas upsetplot matplotlib
```

```python

import upsetplot
from upsetplot import from_memberships
from matplotlib import pyplot as plt
import pandas as pd
import ast

# Load data
df = pd.read_csv("for_upset_plot_all.csv")

# Remove potential header row issue
df = df2.drop(axis=0, index=[1])

# Prepare data for UpSet plot
code = "example = from_memberships(["
for v in df['variants']:
    code += str(v) + ","
code += "],\ndata=["
for c in df['match_count']:
    code += str(c) + ", "
code += "])"

exec(code)

# Create the UpSet plot
plot = upsetplot.plot(
    example, 
    sort_by='cardinality', 
    facecolor='#2F5597',
    show_counts=True,
    element_size=45
)

# Customize the plot
fig = plt.gcf()

for ax in fig.axes:
    for text in ax.texts:
        text.set_fontsize(10)

    # Adjust grid and bar order
    if hasattr(ax, 'containers') and len(ax.containers) > 0:
        ax.grid(True, zorder=0, alpha=0.5)
        for container in ax.containers:
            for patch in container:
                patch.set_zorder(3) 

# Add title
plt.suptitle('Lactase Persistence Variant Combinations in LCT Enhancer Region', fontsize=12)

# Save as PNG and PDF
plt.savefig("upsetPlot_all_positions.png", dpi=600, bbox_inches="tight") 
plt.savefig("upsetPlot_all_positions.pdf", format='pdf', bbox_inches="tight") 
plt.show()
```

### For components

``` python
import upsetplot
from upsetplot import from_memberships
from matplotlib import pyplot as plt
import pandas as pd
import ast

for comp in components:
    df = pd.read_csv(f"for_upset_plot_{comp}.csv")
    df = df[df['variants'] != "[]"]

    # df.to_csv(f"for_upset_plot_{comp}_newVariant.csv", index=False)
    
    code = "example = from_memberships(["
    for v in df['variants']:
        code += str(v)+","
    code += "],\ndata=["
    for c in df['match_count']:
        code += str(c)+", "
    code += "])"

    exec(code)

    
    # Create the plot
    plot = upsetplot.plot(example, 
        sort_by='cardinality', 
        facecolor='#2F5597',
        show_counts=True,
        element_size=45)
    
    # Get the current figure
    fig = plt.gcf()
    
    # Fix for the grid and z-order
    for ax in fig.axes:
        # Adjust text size
        for text in ax.texts:
            text.set_fontsize(10)
    
        # Find the horizontal bar plot and adjust its grid
        if hasattr(ax, 'containers') and len(ax.containers) > 0:
            # This is likely the horizontal bar plot
            ax.grid(True, zorder=0, alpha=0.5)  # Put grid behind with some transparency
            for container in ax.containers:
                for patch in container:
                    patch.set_zorder(3)  # Put bars in front
    
    # Add title
    plt.suptitle(f"Lactase Persistence Variant Combinations in LCT Enhancer Region ({comp})", fontsize=12)
    
    # Save as PNG and PDF
    pyplot.savefig(f"upsetPlot_{comp}_positions.png", dpi=600, bbox_inches="tight")
    pyplot.savefig(f"upsetPlot_{comp}_positions.pdf", format='pdf', bbox_inches="tight")
    pyplot.show()

```
