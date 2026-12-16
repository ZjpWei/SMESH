# SMESH — analysis code

Code for the analyses in *Structure-learning meta-analysis resolves cross-context heterogeneity in microbiome associations*.

This folder contains the pipeline: data preprocessing, the simulation studies, and the
real-data model fits. Scripts that draw the figures and build the supplementary tables live
in [`../Rscript/`](../Rscript).

---

## Dependencies

Most dependencies are on CRAN or Bioconductor:

```r
install.packages(c("tidyverse", "dplyr", "tidyr", "tibble", "purrr", "readr", "readxl",
                   "stringr", "data.table", "jsonlite", "openxlsx", "writexl",
                   "ggplot2", "scales", "ggpubr", "ggtext", "patchwork",
                   "mclust", "cluster", "clue", "sparcl", "scam", "MicrobiomeStat"))

BiocManager::install(c("ANCOMBC", "maaslin3", "S4Vectors", "TreeSummarizedExperiment"))
```

Three are installed from source:

| Package | Purpose | Source |
|---|---|---|
| `PALM` (0.1.1) | per-study absolute-abundance association summaries | <https://github.com/ZjpWei/PALM_package>, release `Package_v2` |
| `miMeta` (2.1.0) | SMESH (`smesh.summary()`), and Melody, the fixed-effect meta-analysis benchmark | <https://github.com/ZjpWei/miMeta>, release `Package(v2.1.0)` |
| `MIDASim` | semi-synthetic count simulation | <https://github.com/mengyu-he/MIDASim> |

```r
remotes::install_github("ZjpWei/PALM_package@Package_v2")
remotes::install_github("ZjpWei/miMeta@Package(v2.1.0)")
remotes::install_github("mengyu-he/MIDASim")
```

SMESH is fitted with `miMeta::smesh.summary()` through [`../utility/smesh_miMeta.R`](../utility/smesh_miMeta.R),
which saves each fit in the layout the figure scripts read. The same file holds `fe_fit()`, the
fixed-effect meta-analysis of the comparison methods (True-cluster FE, SKM + FE, SHC + FE): the
l0-penalized selection of SMESH with one cluster. The two simulation scripts share
[`../utility/simulation.R`](../utility/simulation.R), and `ancombc.R` wraps ANCOM-BC2.

---

## The pipeline

| Script | What it does | Output |
|---|---|---|
| `0_preprocessing.R [GMrepo] [HGMT] [CRC]` | raw data → the inputs the association models consume, and the simulation template; with no argument all three parts run | `GMrepo_analysis/Data/`, `HGMT_analysis/Data/`, `CRC_analysis/Data/`, `Simulation/Data/CRC_template.Rdata` |
| `1_simulation_stage1.R` | one simulation replicate: SMESH (at the true G) vs the benchmark methods | `Simulation/Sim_CRC_stage1/` |
| `2_simulation_stage2.R` | one simulation replicate: SMESH (G chosen from 1 to 5 by the smallest GIC) on four input summary types | `Simulation/Sim_CRC_stage2/` |
| `3_summary_statistics.R <app> <method>` | per-context association summaries on the analysis features, one application and one method at a time | `<app>/Data/Summary_stat_<method>.Rdata` |
| `4_real_data_analysis.R` | one model fit for one application | `<app>_loso/Model<G>_<method>_s<s>.Rdata` |
| `5_gmrepo_sensitivity.R taxonomy`, `5_gmrepo_sensitivity.R filtering` | pan-disease sensitivity: genus level; feature filter of more than 3 diseases (345 species) | `GMrepo_analysis/Sensitivity/res_genus_G2.Rdata`, `res_species_X3_G2.Rdata` |
| `6_comparison_models.R` | comparison-method models at the selected G, all three applications | `<app>/Model/SKMean_FE_G<G>.Rdata`, `SHC_FE_G<G>.Rdata`, `Melody_model.Rdata` |
| `7_skm_shc_gap.R <app>` | the number of clusters SKM and SHC choose themselves: gap statistic with the one-standard-error rule, all contexts and each leave-one-context-out run | `<app>/Model/SKM_SHC_gap.Rdata` |
