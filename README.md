---
editor_options: 
  markdown: 
    wrap: 72
---

# Diet-associated gut microbiome analysis

**Author:** Jiyan Xu\
**Date:** 2026-04-10

## Overview

This project analyzes gut microbiome profiles from a healthy cohort in
Freiburg across dietary patterns (omnivore, vegetarian, vegan), based on
16S rRNA gene sequencing. The study investigates how dietary patterns
influence microbial composition, interaction networks, and host
physiological parameters.

## Project structure

```
Project/
├── scripts/     # analysis scripts
├── R/           # reusable functions
├── data/        # (no raw data stored here)
├── results/     # figures and tables
├── config/      # path configuration
└── reports/     # final outputs
```

## Data

Raw sequencing data:  xx at NCBI SRA under accession: PRJXXXX

Processed data:  Available in `data/processed/` (included in this
repository)

Note: Raw data are not included in this repository due to size
limitations.

## Reproducibility

### Analysis overview

-   Nutrient dimension reduction(e.g., PCA)
-   Alpha and beta diversity analysis
-   Microbial association networks (SPRING)
-   Mediation analysis between dietary pattern and blood biomarkers

### Requirements

-   R (\>= 4.4)
-   Packages: tidyverse, phyloseq, vegan, igraph, ggraph

### Run analysis

Scripts should be executed in the following order:

1.  scripts/01_import_data.R\
2.  scripts/02_clean_metadata.R\
3.  scripts/03_analysis/\
4.  scripts/04_visualization/

## Results

-   Figures: `results/figures/`
-   Tables: `results/tables/`

## Author

Jiyan Xu\
PhD student, Charité – Universitätsmedizin Berlin\
[jiyan.xu\@charite.de](mailto:jiyan.xu@charite.de){.email}

## Citation

If you use this code, please cite:

Xu et al., xxxx, 2026 (in preparation)
