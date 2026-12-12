# Simulation jobs on the HTCondor cluster

One job per replicate. Each line of `number.txt` is one replicate,
`<s> <Ka.per> <pos.pt> <u> <scenario>`: 50 replicates x 4 signature proportions x
5 scenarios gives 1,000 lines.

| Submit file | Runs | Returns |
|---|---|---|
| `Sim_CRC_stage1.sub` | `Analysis/1_simulation_stage1.R`: SMESH-PALM at the true G, True-cluster FE, SKM + FE, SHC + FE and Melody | `Sim_CRC_stage1/res_*.Rdata` |
| `Sim_CRC_stage2_PALM.sub` | `Analysis/2_simulation_stage2.R ... PALM`: SMESH with G chosen from 1 to 5 by the smallest GIC | `Sim_CRC_stage2/palm_res_*.Rdata` |
| `Sim_CRC_stage2_ANCOMBC2.sub` | the same, ANCOM-BC2 summary statistics | `Sim_CRC_stage2/ancombc2_res_*.Rdata` |
| `Sim_CRC_stage2_LinDA.sub` | the same, LinDA summary statistics | `Sim_CRC_stage2/linda_res_*.Rdata` |
| `Sim_CRC_stage2_MaAsLin3.sub` | the same, MaAsLin3 summary statistics | `Sim_CRC_stage2/maaslin3_res_*.Rdata` |

## Submit folder on the cluster

```
Analysis/1_simulation_stage1.R
Analysis/2_simulation_stage2.R
utility/simulation.R
utility/smesh_miMeta.R
utility/ancombc.R
Data/CRC_template.Rdata          (Simulation/Data/CRC_template.Rdata)
number.txt
Sim_CRC_stage1.sh, Sim_CRC_stage1.sub
Sim_CRC_stage2_<method>.sh, Sim_CRC_stage2_<method>.sub   (PALM, ANCOMBC2, LinDA, MaAsLin3)
log/  err/  out/                 (empty folders, made before submitting)
```

Every job is sent `Analysis`, `utility` and `Data`, so keep only these files in
those folders. A job links `Simulation/Data` and `Simulation/Sim_CRC_stage*` to
the transferred folders, so the scripts run unchanged from the project root.

All jobs run in `weizhoujp/r-docker:4.5.0.5`, the container of the real-data
analyses, with miMeta 2.1.0 (commit 5577ecd). `utility/smesh_miMeta.R` stops if
the installed miMeta lacks the `smesh.summary()` these scripts are written for.

The ANCOMBC2 jobs are the exception: they run in `weizhoujp/r-ancombc2:4.5.0.0`,
built from `ANCOMBC2.Dockerfile`. `ancombc2()` reads the TreeSummarizedExperiment
that `utility/ancombc.R` gives it through mia and microbiome, which 4.5.0.5 does
not have. The image holds only the packages these jobs load, at the versions of
4.5.0.5: the same R 4.5.0 base, CRAN as of 2 April 2026, Bioconductor 3.22, and
the same commits of ANCOMBC, PALM, miMeta and MIDASim, so a replicate simulates
the same data in both images. Build it from the project root:

```
docker buildx build --platform linux/amd64 -f Analysis/cluster/ANCOMBC2.Dockerfile \
  -t weizhoujp/r-ancombc2:4.5.0.0 --push Analysis/cluster
```

The build fails if a version differs from 4.5.0.5 or if `ancombc2()` cannot fit a
TreeSummarizedExperiment.

Copy the returned `Sim_CRC_stage1/` and `Sim_CRC_stage2/` folders to
`Simulation/` in the project. The figure scripts read them there.
