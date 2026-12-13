# SMESH analysis

## Introduction

This project holds the analyses of the `SMESH` paper. Follow the `README.md` file in each code
folder to reproduce the simulations and the three real data applications. The analyses use
`miMeta` version `2.1.0` and `PALM` version `0.1.1`, available from the
[miMeta](https://github.com/ZjpWei/miMeta/releases) and
[PALM](https://github.com/ZjpWei/PALM_package/releases) release pages.

SMESH is an end-to-end pipeline that combines reliable within-study estimation of AA association
effects and their uncertainty with a new structure-learning meta-analysis model. Unlike methods
that impose a common effect, require prespecified context groups, or separate clustering from
meta-analytic signature selection, SMESH jointly learns association-defined context clusters and
sparse cluster-level effects.

The project holds three real-data applications and two simulation studies:

| Application | Contexts | Taxa |
|---|---|---|
| **Pan-disease** | 12 diseases, 29 datasets | 235 species |
| **Pan-tumor** | 11 tumour types, 24 datasets | 149 genera |
| **Colorectal neoplasia** | 26 studies (project × stage strata) | 273 species |

---

## Structure

```
SMESH/
    ├── Analysis/           the pipeline, run in order   — see Analysis/README.md
    ├── Rscript/            figures and tables, run afterwards — see Rscript/README.md
    ├── utility/            the SMESH wrapper and shared helpers — see utility/README.md
    ├── Data/               raw inputs, as downloaded
    ├── GMrepo_analysis/    pan-disease: processed data, fits, panels
    ├── HGMT_analysis/      pan-tumor: processed data, fits, panels
    ├── CRC_analysis/       colorectal neoplasia: processed data, fits, panels
    ├── Simulation/         simulation template, replicates and panels
    └── Figure/             the assembled figures and supplementary tables
```

## Data

`Data/` holds the raw inputs of the three applications. For the colorectal neoplasia
application, the source repository (Piccinno et al., 2025) includes 17 projects; `Data/CRC/`
holds only the 12 projects that form at least one context, i.e. a project × stage stratum with at
least 10 cases and 10 controls. The other five studies form no context, so leaving them out
changes none of the outputs.

## References

* Wei Z, Chen G, Tang ZZ. Structure-learning meta-analysis resolves cross-context heterogeneity in microbiome associations.

## Contact

If you have questions about the code or the analyses presented in this project, please feel free to contact me [Zhoujingpeng Wei](mailto:zwei74@wisc.edu?subject=[GitHub]%20SMESH%20paper%20analysis).
