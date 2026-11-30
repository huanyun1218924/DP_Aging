# Metabolomic signatures of dietary patterns and healthy longevity: an integrative multi-omics analysis
## 📌 Overview

This repository contains the simulated sample data and main analysis code for a integrative study investigating the associations between diet, circulating metabolome in relation to healthy longevity. The analysis utilizes diet, metabolomics, genetics, inflammatory biomarkers, and clinical phenotypes from four prospective U.S. cohorts.


## 📂 Repository Structure
```text
├── code/
│   ├── Figure 2.R
│   ├── Figure 3.do
│   ├── Figure 4.R
│   ├── Figure 5.R
│   └── Figure 6.R
│
└── README.md

Note: Individual-level data are not included in this repository because of data-use and participant confidentiality restrictions.
```

## 🧬 Main Analysis Code
- `Figure 2.R`: Examine the associations between dietary metabolomic signatures and three complementary measures of healthy longevity: healthspan, lifespan, and multidimensional healthy aging.

- `Figure 3.do`: Estimate the differences in life expectancy from age 45 to 100 years between individuals in the top and bottom deciles of dietary patterns or dietary metabolomic signatures.

- `Figure 4.R`: Examine the associations between individual metabolites within the dietary metabolomic signatures and the specific domains of each healthy longevity outcome.

- `Figure 5.R`: Examine the interplay between genetic susceptibility and dietary metabolomic signatures: This involved (1) examining the associations between outcome-specific polygenic risk scores (PRSs) and corresponding healthy longevity outcomes, and (2) testing multiplicative and additive interactions between outcome-specific PRSs and dietary metabolomic signatures or dietary patterns.
 
- `Figure 6.R`: Explore the potential role of systemic inflammation in linking diet and diet-related metabolic responses to healthy longevity: This involved (1) examining the associations between chronological age and inflammatory biomarkers; (2) examining the associations between individual metabolites within the dietary metabolomic signatures and inflammatory biomarkers; (3) evaluating the potential mediating role of inflammatory biomarkers in the associations between dietary metabolomic signatures and healthy longevity outcomes; and (4) investigating the interplay between inflammation-related polygenic risk scores (PRSs) and dietary metabolomic signatures in relation to inflammatory biomarker levels and healthy longevity outcomes.


## 💻 Environment & Dependencies
- R version: `v4.3.3 (2024-02-29)`; Stata version: 18.0
- Platform: `x86_64-pc-linux-gnu (64-bit)`
- Running under: `Rocky Linux 9.9 (Blue Onyx)`
- BLAS:   `/app/R-4.3.3@i86-rhel9.0/lib64/R/lib/libRblas.so`
- LAPACK: `v3.9.0`

The following core packages are required:
- **Data processing**: `data.table_1.18.6.1`, `readxl_1.6.0`, `tidyr_1.3.2`, `plyr_1.8.9`, `dplyr_1.2.1`, `openxlsx_4.2.9`
- **Data analysis**:   `coxme_2.2-22`, `survival_3.8-3`, `metafor_5.2-1`, `lmtest_0.9-40`, `CMAverse_0.1.0`, `interactionR_0.1.7`, `psych_2.6.9`, `corrplot_0.95`
- **Visualization**:   `ggplot2_4.0.3`, `ComplexHeatmap_2.25.3`, `RColorBrewer_1.1-3`, `circlize_0.4.18`, `gridExtra_2.3.1`, `ggrepel_0.9.8`, `cowplot_1.2.0`, `ggalluvial_0.12.6` 


## 📧 Contact
For questions regarding the analysis or code, please contact:

Huan Yun, Harvard T.H. Chan School of Public Health, huanyun@hsph.harvard.edu
