# Input data

Place these files in this folder with exactly these names:

| File name | What it is | Where to get it |
|---|---|---|
| `Supplemental_Tables_S1-S16.xlsx` | Supplemental Tables S1-S16 of the paper | Supplemental information of the article in *iScience* |
| `Mousa2025_SupplementaryTables.xlsx` | Supplementary Tables of Mousa et al. (2025); only "Supplementary Table 10" (per-participant supervised ADMIXTURE proportions) is used | File `media-1.xlsx` in the supplementary material of Mousa et al. (2025), https://doi.org/10.1101/2025.09.12.25334546 |
| `ensembl_exons_GRCh38.json` | Exon coordinates (GRCh38) of the canonical *LCT* (ENST00000264162) and *MCM6* (ENST00000264156) transcripts, listed in exon-rank order | Bundled; taken from Ensembl |
| `naturalearth_region.json` | Country outlines for the graphical abstract (Natural Earth 1:110m admin-0 countries, public domain), clipped to 30-65°E, 8-42°N | Bundled; from Natural Earth (https://www.naturalearthdata.com) |

Only Figure 4A, Table S11 and the graphical abstract need the Mousa et al. file. All other outputs need only the Supplemental Tables
and the exon file.

The scripts read the sheets they need once and keep a copy in `outputs/cache/`; delete that folder if an
input file is replaced.
