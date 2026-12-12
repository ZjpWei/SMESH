# syntax=docker/dockerfile:1
#
# Container of the stage 2 simulation jobs of SMESH-ANCOMBC2
# (Sim_CRC_stage2_ANCOMBC2.sub), with only the packages those jobs load.
#
# It matches weizhoujp/r-docker:4.5.0.5, the container of the other
# simulation jobs, so a replicate simulates the same data in both: the same
# r-base 4.5.0 image (R 4.5.0, OpenBLAS), the same CRAN snapshot (2026-04-02),
# Bioconductor 3.22, and the same GitHub commits of ANCOMBC, PALM, miMeta and
# MIDASim.  In addition it has mia and microbiome, which ANCOMBC::ancombc2()
# needs to read the TreeSummarizedExperiment that utility/ancombc.R gives it.
#
# Build for the cluster (x86_64) from the project root:
#   docker buildx build --platform linux/amd64 -f Analysis/cluster/ANCOMBC2.Dockerfile \
#     -t weizhoujp/r-ancombc2:4.5.0.0 --push Analysis/cluster

FROM r-base:4.5.0

RUN apt-get update && apt-get install -y --no-install-recommends \
      cmake libcurl4-gnutls-dev libssl-dev libxml2-dev zlib1g-dev libuv1-dev \
      libgsl-dev libgmp-dev libmpfr-dev libglpk-dev \
      libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
      libpng-dev libtiff-dev libjpeg-dev libwebp-dev libcairo2-dev libxt-dev \
 && rm -rf /var/lib/apt/lists/*

## CRAN packages come from the Posit snapshot of 2026-04-02.
ENV R_REMOTES_UPGRADE=never
RUN echo 'options(repos = c(CRAN = "https://packagemanager.posit.co/cran/2026-04-02"))' >> /etc/R/Rprofile.site

COPY <<'EOF' /opt/install_check.R
## Stops the build when one of the packages did not install.
installed <- function(pk) {
  miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) stop("not installed: ", paste(miss, collapse = ", "))
}
EOF

RUN Rscript -e 'install.packages(c("remotes", "BiocManager")); source("/opt/install_check.R"); installed(c("remotes", "BiocManager"))'

## The simulation (MIDASim, scam) and the scoring (mclust).
RUN Rscript -e 'pk <- c("MASS", "pracma", "psych", "scam", "mclust"); install.packages(pk); source("/opt/install_check.R"); installed(pk)'

## ANCOM-BC2 reads a TreeSummarizedExperiment through mia and microbiome.
RUN Rscript -e 'pk <- c("S4Vectors", "TreeSummarizedExperiment", "mia", "microbiome"); BiocManager::install(pk, version = "3.22", update = FALSE, ask = FALSE); source("/opt/install_check.R"); installed(pk)'

## ANCOMBC needs CVXR, whose solver clarabel is written in Rust; the Debian
## rustc and cargo build it, as in weizhoujp/r-docker:4.5.0.5.
RUN apt-get update && apt-get install -y --no-install-recommends cargo rustc \
 && rm -rf /var/lib/apt/lists/*

RUN Rscript -e 'remotes::install_github("mengyu-he/MIDASim@098a20933a95b7d18cb5667b1da225ac1ce80e74", build_vignettes = FALSE, upgrade = "never")' \
 && Rscript -e 'remotes::install_github("ZjpWei/PALM_package@d8343344d67039f406bbe3d67c1cf22410f47571", upgrade = "never")' \
 && Rscript -e 'remotes::install_github("ZjpWei/miMeta@5577ecdeb57bd1f880cb35c527baa62546b6cb08", upgrade = "never")' \
 && Rscript -e 'remotes::install_github("FrederickHuangLin/ANCOMBC@1ee71a16aae41c699cd7a8ecc001bf0d4960e01e", upgrade = "never")'

## The build fails unless every version matches weizhoujp/r-docker:4.5.0.5 and
## ancombc2() fits a TreeSummarizedExperiment the way utility/ancombc.R calls it.
COPY <<'EOF' /opt/image_check.R
sha <- function(p) packageDescription(p)$RemoteSha
ver <- function(p) format(packageVersion(p))
print(sessionInfo()$BLAS)
stopifnot(
  getRversion() == "4.5.0",
  format(BiocManager::version()) == "3.22",
  sha("ANCOMBC") == "1ee71a16aae41c699cd7a8ecc001bf0d4960e01e",
  sha("PALM")    == "d8343344d67039f406bbe3d67c1cf22410f47571",
  sha("miMeta")  == "5577ecdeb57bd1f880cb35c527baa62546b6cb08",
  sha("MIDASim") == "098a20933a95b7d18cb5667b1da225ac1ce80e74",
  ver("scam") == "1.2.22", ver("mgcv") == "1.9.3", ver("Matrix") == "1.7.3",
  ver("MASS") == "7.3.65", ver("pracma") == "2.4.6", ver("psych") == "2.6.3",
  ver("mclust") == "6.1.2", ver("TreeSummarizedExperiment") == "2.18.0",
  ver("CVXR") == "1.8.1", ver("clarabel") == "0.11.2",
  grepl("n_clusterings_empty", paste(deparse(body(miMeta::smesh.summary)), collapse = "")))
for (p in c("ANCOMBC", "mia", "microbiome", "TreeSummarizedExperiment", "S4Vectors",
            "PALM", "miMeta", "MIDASim", "scam", "mclust", "CVXR", "clarabel"))
  cat(sprintf("%-26s %s\n", p, ver(p)))

suppressPackageStartupMessages(library(ANCOMBC))
set.seed(1)
counts <- matrix(rnbinom(60 * 40, mu = 50, size = 2), 60, 40,
                 dimnames = list(paste0("taxon", 1:60), paste0("sample", 1:40)))
meta <- data.frame(disease = rep(0:1, 20), row.names = colnames(counts))
tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
  assays = S4Vectors::SimpleList(counts = counts), colData = S4Vectors::DataFrame(meta))
fit <- ancombc2(data = tse, assay_name = "counts", tax_level = NULL,
                fix_formula = "disease", rand_formula = NULL,
                p_adj_method = "fdr", pseudo = 0,
                prv_cut = 0, lib_cut = 0, s0_perc = 0.05,
                group = NULL, struc_zero = FALSE, neg_lb = FALSE,
                alpha = 0.05, n_cl = 1, verbose = FALSE,
                global = FALSE, pairwise = FALSE, dunnet = FALSE, trend = FALSE,
                iter_control = list(tol = 1e-5, max_iter = 20, verbose = FALSE),
                em_control = list(tol = 1e-5, max_iter = 100))
stopifnot(nrow(fit$res) == 60, !anyNA(fit$res$lfc_disease))
cat("ancombc2 on a TreeSummarizedExperiment: ok\n")
EOF
RUN Rscript /opt/image_check.R
