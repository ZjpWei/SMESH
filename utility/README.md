# Utility files

| File | Contents |
|---|---|
| `smesh_miMeta.R` | `smesh_fit()`: fits SMESH with `miMeta::smesh.summary()` and returns each fit in the layout the figure and table scripts read; `fe_fit()`: the fixed-effect meta-analysis of the comparison methods, SMESH with one cluster. Both use EBIC by default. The file stops if the installed miMeta lacks the `smesh.summary()` these scripts are written for. |
| `simulation.R` | shared parts of the two simulation scripts: data generation, evaluable features, scoring |
| `ancombc.R` | ANCOM-BC2 wrapper used to produce comparison summary statistics |
| `heatmap_util.R` | helpers of the figure and table scripts: signature groups, heat maps, cluster matching, leave-one-context-out retention and consensus |
