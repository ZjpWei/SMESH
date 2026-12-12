# =============================================================================
#   7_skm_shc_gap.R  --  number of clusters of SKM and SHC by the gap statistic
# =============================================================================
#  4_real_data_analysis.R fits sparse k-means (SKM) and sparse hierarchical
#  clustering (SHC) at a given G.  This script lets the two methods choose G
#  themselves, for the comparison of selected G in Supplementary Figs. S3b-S5b:
#  the gap statistic (Tibshirani, Walther and Hastie, 2001) with the
#  one-standard-error rule, over G = 1, ..., G_max, for the fit on every context
#  and for each leave-one-context-out run.
#
#  For each run the contexts are clustered on the same z-score matrix as in
#  4_real_data_analysis.R, and at each G by the method's own procedure:
#    SKM  sparse k-means with K = G, its L1 bound chosen by sparcl's
#         permutation rule at that G
#    SHC  sparse hierarchical clustering cut into G clusters, its L1 bound
#         chosen by sparcl's permutation rule
#  The gap statistic is cluster::clusGap() with squared Euclidean distances
#  (d.power = 2, as in the original proposal) and `B` reference data sets drawn
#  uniformly over the box aligned with the principal components of the data
#  (spaceH0 = "scaledPCA").  Each reference data set is clustered by the same
#  method, with the L1 bound chosen on the data.  G is the smallest G with
#      Gap(G) >= Gap(G + 1) - s(G + 1)
#  (cluster::maxSE(method = "Tibs2001SEmax")).
#
#  Usage, from the project root:
#      Rscript Analysis/7_skm_shc_gap.R <application>
#      Rscript Analysis/7_skm_shc_gap.R GMrepo
#
#  Output: <app>/Model/SKM_SHC_gap.Rdata
#    gap_G    one row per method and run: method (SKM, SHC), s (1..L for the
#             leave-one-context-out runs, 100 for all contexts) and G
#    gap_tab  the clusGap table of each run (logW, E.logW, gap, SE.sim),
#             named "<method>_s<s>"
# =============================================================================

  rm(list = ls())

  library(sparcl)
  library(cluster)

  ## ---- per-application settings ----------------------------------------------
  ## `G_max` is the largest candidate G, as for SMESH; `nperms_sparse` the
  ## number of permutations sparcl uses to choose the L1 bound, as in
  ## 4_real_data_analysis.R.
  APPS <- list(
    GMrepo = list(data_dir = "./GMrepo_analysis/Data", model_dir = "./GMrepo_analysis/Model",
                  smesh_obj = "summary_stat_meta_filter", G_max = 6, nperms_sparse = 50),
    HGMT   = list(data_dir = "./HGMT_analysis/Data",   model_dir = "./HGMT_analysis/Model",
                  smesh_obj = "summary_stat_meta_filter", G_max = 6, nperms_sparse = 30),
    CRC    = list(data_dir = "./CRC_analysis/Data",    model_dir = "./CRC_analysis/Model",
                  smesh_obj = "summary_stat_filter",      G_max = 5, nperms_sparse = 50)
  )

  B <- 100   # reference data sets of the gap statistic

  ## ---- inputs -----------------------------------------------------------------
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1 || !args[1] %in% names(APPS))
    stop("need <application>, one of ", paste(names(APPS), collapse = ", "), "\n",
         "  Rscript Analysis/7_skm_shc_gap.R GMrepo")
  if (!dir.exists("utility"))
    stop("run this from the project root, e.g. Rscript Analysis/7_skm_shc_gap.R GMrepo")

  app <- args[1]
  cfg <- APPS[[app]]

  e <- new.env()
  load(file.path(cfg$data_dir, "Summary_stat_SMESH.Rdata"), envir = e)
  summary_stats <- get(cfg$smesh_obj, envir = e)
  L <- length(summary_stats)


  # =============================================================================
  #  Helpers
  # =============================================================================

  #' The contexts x taxa z-score matrix SKM and SHC cluster, with context `s`
  #' left out (s = 100 keeps every context); as in 4_real_data_analysis.R, a
  #' feature a context could not estimate is entered as 0.
  zscore_matrix <- function(s) {
    sums <- summary_stats[-s]
    feature_ID <- unique(unlist(lapply(sums, function(d) rownames(d$est)[!is.na(d$est)])))
    z <- vapply(sums, function(d) d$est[feature_ID, 1] / d$stderr[feature_ID, 1],
                numeric(length(feature_ID)))
    z[is.na(z)] <- 0
    rownames(z) <- feature_ID
    t(z)
  }

  #' sparcl prints its progress with cat(); keep the log readable.
  quietly <- function(expr) {
    out <- NULL
    invisible(capture.output(out <- expr))
    out
  }

  #' The clustering of one method at each G, as clusGap() calls it:
  #' FUNcluster(x, k) returns list(cluster = ...).  The L1 bounds are chosen on
  #' the data `X` and reused for the reference data sets.
  make_FUNcluster <- function(method, X) {
    if (method == "SKM") {
      w <- vapply(2:cfg$G_max, function(k) {
        quietly(KMeansSparseCluster.permute(X, K = k, nperms = cfg$nperms_sparse,
                                            silent = TRUE))$bestw
      }, numeric(1))
      names(w) <- 2:cfg$G_max
      function(x, k) {
        list(cluster = quietly(KMeansSparseCluster(x, K = k, wbounds = w[[as.character(k)]],
                                                   silent = TRUE))[[1]]$Cs)
      }
    } else {
      w <- quietly(HierarchicalSparseCluster.permute(X, nperms = cfg$nperms_sparse))$bestw
      ## clusGap() asks for every k on the same data set in turn; the tree does
      ## not depend on k, so it is built once per data set.
      last_x <- NULL; last_hc <- NULL
      function(x, k) {
        if (!identical(x, last_x)) {
          last_hc <<- quietly(HierarchicalSparseCluster(x, wbound = w, silent = TRUE))$hc
          last_x  <<- x
        }
        list(cluster = cutree(last_hc, k = k))
      }
    }
  }


  # =============================================================================
  #  Gap statistic for every run
  # =============================================================================

  runs    <- c(seq_len(L), 100)
  gap_G   <- NULL
  gap_tab <- list()

  for (method in c("SKM", "SHC")) {
    for (s in runs) {
      X <- zscore_matrix(s)
      set.seed(123)
      FUNcluster <- make_FUNcluster(method, X)
      gs <- clusGap(X, FUNcluster = FUNcluster, K.max = cfg$G_max, B = B,
                    d.power = 2, spaceH0 = "scaledPCA", verbose = FALSE)
      tab <- gs$Tab
      G   <- maxSE(tab[, "gap"], tab[, "SE.sim"], method = "Tibs2001SEmax")

      gap_G <- rbind(gap_G, data.frame(method = method, s = s, G = G))
      gap_tab[[paste0(method, "_s", s)]] <- tab
      message(sprintf("%s %-3s s = %3d: G = %d   gap %s", app, method, s, G,
                      paste(sprintf("%.3f", tab[, "gap"]), collapse = " ")))
    }
  }

  dir.create(cfg$model_dir, showWarnings = FALSE, recursive = TRUE)
  out <- file.path(cfg$model_dir, "SKM_SHC_gap.Rdata")
  save(gap_G, gap_tab, B, file = out)
  message("saved: ", out)
