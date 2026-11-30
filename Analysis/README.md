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
                   "stringr", "ggplot2", "scales", "openxlsx", "jsonlite",
                   "abess", "glmtlp", "glmnet", "scam", "mclust", "cluster",
                   "sparcl", "sClust", "coin", "UpSetR"))

BiocManager::install(c("phyloseq", "ANCOMBC", "maaslin3", "MicrobiomeStat",
                       "S4Vectors", "TreeSummarizedExperiment"))
```

`MASS` and `Matrix` are also used; both ship with R.

Three are installed from source:

| Package | Purpose | Source |
|---|---|---|
| `PALM` (0.1.1) | per-study absolute-abundance association summaries | <https://github.com/ZjpWei/PALM_package> |
| `miMeta` (2.1.0, SMESH solver v6) | SMESH (`smesh.summary()`), and Melody, the fixed-effect meta-analysis benchmark | <https://github.com/ZjpWei/miMeta> |
| `MIDASim` | semi-synthetic count simulation | <https://github.com/mengyu-he/MIDASim> |

`abess` and `glmtlp`, the sparse solvers used by `PALM_tune.R` (and `abess` by miMeta's SMESH), are on CRAN and are in the list above.

SMESH is fitted with `miMeta::smesh.summary()` through [`../utility/smesh_miMeta.R`](../utility/smesh_miMeta.R),
which saves each fit in the layout the figure scripts read. `PALM_tune.R` and `ancombc.R` in the
same folder are sourced by the scripts that need them.

---

## The pipeline

| Script | What it does | Output |
|---|---|---|
| `0_preprocessing.R [GMrepo] [HGMT] [CRC]` | raw data → the inputs the association models consume, and the simulation template; with no argument all three parts run | `GMrepo_analysis/Data/`, `HGMT_analysis/Data/`, `CRC_analysis/Data/`, `Simulation/Data/CRC_template_260.Rdata` |
| `1_simulation_stage1.R` | one simulation replicate: SMESH vs the benchmark methods | `Simulation/Sim_CRC_stage1/` |
| `2_simulation_stage2.R` | one simulation replicate: SMESH across four input summary types | `Simulation/Sim_CRC_stage2/` |
| `3_summary_statistics.R <app> <method>` | per-context association summaries on the analysis features, one application and one method at a time | `<app>/Data/Summary_stat_<method>.Rdata` |
| `4_real_data_analysis.R` | one model fit for one application | `<app>_loso/Model<G>_<method>_s<s>.Rdata` |
| `5_gmrepo_sensitivity.R` | pan-disease sensitivity: taxonomy level, feature filter | `GMrepo_analysis/Sensitivity/res_genus_G2.Rdata`, `res_species_X4_G2.Rdata` |
| `6_comparison_models.R` | comparison-method models at the selected G, all three applications | `<app>/Model/SKMean_FE_G<G>.Rdata`, `SHC_FE_G<G>.Rdata`, `Melody_model.Rdata` |

### Controls are used once

The comparisons that enter one analysis never share a control sample, so their
estimates are independent. `0_preprocessing.R` enforces this in each application:

| Application | Rule | Seed |
|---|---|---|
| Pan-disease | A project's controls are divided evenly between its diseases, by donor: all runs of a donor go to one disease. If that would leave fewer than 10 controls per disease, the disease with the fewest cases is dropped from that project. The allocation is written to `GMrepo_analysis/Data/control_allocation.csv`. | 20262026 |
| Pan-tumor | The one project with several tumour types (PRJNA626591) contributes a single comparison: glioma and meningioma are analysed together as "Brain Tumor", and brain metastasis is left out. | – |
| Colorectal | A study's controls are divided between its stage strata in proportion to the number of cases. | 20252025 |

### Filter first, then the summary statistics

One rule holds in all three applications and for every method. The analysis features are
decided first, from prevalence alone, and every count table is reduced to them; only then
does `3_summary_statistics.R` run the association methods, so all of them see the same
features and the same samples.

| Application | Analysis features | Decided by |
|---|---|---|
| Pan-disease | species with prevalence above 10% in at least one project of a disease, for more than 8 of the 12 diseases (242 species) | `3_summary_statistics.R` |
| Pan-tumor | genera with 10% prevalence in at least 5 tumour types (155 genera) | `0_preprocessing.R` |
| Colorectal | species with 10% prevalence in at least 23 strata (260 species) | `0_preprocessing.R` |

A sample with no read in any analysis feature is removed for every method (two samples in
the pan-disease application). PALM is given the sequencing depth of the table before the
feature filter, and its shifts from the relative to the absolute scale are tuned jointly
over all datasets of an application. Those shifts depend on the features PALM is given,
which is why the features are fixed before it runs.

The cells of `3_summary_statistics.R` (one application, one method) are independent and can
be run in any order or side by side. The pan-disease sensitivity analyses in
`5_gmrepo_sensitivity.R` follow the same rule with their own feature sets.

### Model fits run as cluster jobs

`4_real_data_analysis.R` makes one fit per call, and the leave-one-context-out fits were
run as cluster jobs. The four SMESH fits of each sensitivity analysis were run the same way;
`5_gmrepo_sensitivity.R` reads them from `GMrepo_analysis/GMrepo_sens/` when they are there
and makes them itself otherwise.
