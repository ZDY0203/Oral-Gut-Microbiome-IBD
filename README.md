# Oral and Gut Microbiome Analysis in Inflammatory Bowel Disease

Code for the manuscript:

> Fecal Enrichment of Oral-Associated Taxa in Inflammatory Bowel Disease: A Multicohort Study Across Three Epidemiological Stages

## Overview

This study compares oral and gut microbiomes across 25 countries representing three epidemiological stages of inflammatory bowel disease (IBD).

| Script | Figure | Description |
|---|---|---|
| [FIG1A-D.R](FIG1A-D.R) | 1 | Sample distribution by country, stage, body site and sequencing method |
| [FIG2A-E.R](FIG2A-E.R) | 2 | Microbial diversity, ordination and sources of variation |
| [FIG3A-E.R](FIG3A-E.R) | 3 | Oral and gut genera across epidemiological stages |
| [FIG4A-F.R](FIG4A-F.R) | 4 | Fecal oral enrichment scores and oral-associated species by IBD subtype |
| [FIG5A-B.R](FIG5A-B.R) | 5 | Cross-cohort associations of fecal species with IBD |
| [FIG6A-D.R](FIG6A-D.R) | 6 | Gut metabolic pathways and contributions of oral-associated species |
| [FIG7A-I.R](FIG7A-I.R) | 7 | IBD classification and external evaluation across stages |
| [Supplementary.R](Supplementary.R) | S1–S20 | Supplementary analyses and figures |

## Requirements

Tested on Windows with R 4.5.3 and Python 3.12. See [sessionInfo.txt](sessionInfo.txt) for package versions. The R scripts use Python to prepare inputs and run the plotting code.

### R packages

```r
pkgs <- c(
  "data.table", "dplyr", "forcats", "magrittr", "readxl", "stringr", "tidyr",
  "ggplot2", "ggplotify", "ggpubr", "ggridges", "gtable", "aplot", "cowplot",
  "patchwork", "colorspace", "scales", "viridis", "viridisLite", "ragg",
  "svglite", "rsvg", "sf", "rnaturalearth", "rnaturalearthdata", "vegan",
  "lme4", "lmerTest", "metafor", "minqa", "numDeriv", "pROC", "digest", "jsonlite"
)
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
```

### Python packages

```sh
python -m pip install -r requirements.txt
```

## Data Availability

Extract the companion data archive into a folder named `Zenodo` next to the code folder. Keep `abundance_matrices.zip` compressed. The [panel index](Index/panels.tsv) links each figure to the corresponding analyses and supplementary tables.

| File or directory | Contents |
|---|---|
| `metadata.csv` | Assay, specimen and study-specific participant keys |
| `abundance_matrices.zip` | Microbial profiles, pathway abundances and classifier inputs and predictions |
| `Data/S1`–`Data/S9` | Source tables for Data S1–S9 |
| `measurements/` | Fixed-depth diversity, paired comparisons and model summaries |
| `PlotData/` | Additional plotting data, including effect estimates and ROC coordinates |

The scripts reconstruct figures and tables from processed data and recalculate selected statistics. Model training is documented in [Analysis](Analysis/README.md). See the [input file list](Index/bundled.tsv) for each figure.

## Usage

Run from the code directory with `Rscript` and `python` on PATH.

```sh
Rscript --vanilla FIG1A-D.R          # Figure 1
Rscript --vanilla Supplementary.R    # Figures S1–S20
python -B run.py                    # All figures and tables
```

To compare the reconstructed tables with the published-format workbooks, place `Data S1.xlsx` through `Data S9.xlsx` in a sibling folder named `Journal` and run `python -B run.py --mode tables --tables ../Journal`.

## Output

Each run creates a new folder under `../Runs/`. Figure panels are saved in `panels/` as PDF or SVG files and table values in `tables/` as TSV and JSON files. Exact rendering depends on package versions and fonts, including Arial.

## Citation

Please cite the manuscript above when using this code.

## License

Original code is available under the [MIT License](LICENSE).

## Contact

For questions about the code or data, please open a GitHub issue.
