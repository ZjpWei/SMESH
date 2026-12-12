# =============================================================================
#   4_real_data_analysis.R  --  fit one model to one real data application
# =============================================================================
#  Takes the context-level association summaries of 3_summary_statistics.R and
#  fits one clustering model to them, either on every context or with one
#  context held out.  One invocation = one (application, G, method, s) cell; the
#  full set of results is produced by looping over the cells.  The three
#  applications differ only in the settings of the APPS table below.
#
#  Usage, from the project root:
#      Rscript Analysis/4_real_data_analysis.R <application> <G> <method> <s>
#      Rscript Analysis/4_real_data_analysis.R HGMT 4 SMESH 100
#
#    application  GMrepo | HGMT | CRC
#    G            number of clusters to fit (1 or more)
#    method       SMESH | ANCOMBC2 | LinDA | MaAsLin3 | SKM | SHC
#    s            context to hold out, 1..L for leave-one-context-out.
#                 Use s = 100 to fit every context: the code subsets with
#                 `summary.stats[-s]`, and a negative index past the end of the
#                 list drops nothing, so s = 100 keeps all of them.  The file
#                 names follow the same convention (`..._s100.Rdata`).
#
#  Output:  <app>_loso/Model<G>_<method>_s<s>.Rdata
#           SMESH / ANCOMBC2 / MaAsLin3 / LinDA save a fitted model object;
#           SKM and SHC save `tab`, a cluster/study data frame.
# =============================================================================

  rm(list = ls())

  library("sparcl")

  ## SMESH: miMeta::smesh.summary(), through smesh_fit() of utility/smesh_miMeta.R,
  ## which returns the fit in the layout the figure scripts read (mu, W, Pi, gic
  ## per covariate).
  SMESH_SRC <- "./utility/smesh_miMeta.R"

  ## Information criterion of every SMESH fit: it selects the support at each G,
  ## and its GIC is the one the figure scripts compare across G, taking the G
  ## with the smallest GIC.  EBIC charges for the number of ways the selected
  ## coefficients can be chosen, which grows with G.
  SUPPORT_IC <- "EBIC"

  ## ---- per-application settings ----------------------------------------------
  ## `nperm` is the number of random starts of each SMESH fit (smesh.summary()'s
  ## `nstart`); `nperms_sparse` the number of permutations sparcl uses to choose
  ## the sparsity bound of SKM and SHC.
  APPS <- list(
    GMrepo = list(
      data_dir  = "./GMrepo_analysis/Data",
      out_dir   = "./GMrepo_analysis/GMrepo_loso",
      objects   = c(SMESH    = "summary_stat_meta_filter",
                    ANCOMBC2 = "summary_stat_meta_filter_ancombc2",
                    MaAsLin3 = "summary_stat_meta_filter_MaAsLin3",
                    LinDA    = "summary_stat_meta_filter_Linda"),
      nperm     = c(SMESH = 100, ANCOMBC2 = 100, MaAsLin3 = 100, LinDA = 100),
      nperms_sparse = 50),
    HGMT = list(
      data_dir  = "./HGMT_analysis/Data",
      out_dir   = "./HGMT_analysis/HGMT_loso",
      objects   = c(SMESH    = "summary_stat_meta_filter",
                    ANCOMBC2 = "summary_stat_meta_filter_ancombc2",
                    MaAsLin3 = "summary_stat_meta_filter_MaAsLin3",
                    LinDA    = "summary_stat_meta_filter_Linda"),
      nperm     = c(SMESH = 200, ANCOMBC2 = 200, MaAsLin3 = 200, LinDA = 200),
      nperms_sparse = 30),
    CRC = list(
      data_dir  = "./CRC_analysis/Data",
      out_dir   = "./CRC_analysis/CRC_loso",
      objects   = c(SMESH    = "summary_stat_filter",
                    ANCOMBC2 = "summary_stat_filter_ancombc2",
                    MaAsLin3 = "summary_stat_filter_MaAsLin3",
                    LinDA    = "summary_stat_filter_LinDA"),
      nperm     = c(SMESH = 50, ANCOMBC2 = 50, MaAsLin3 = 50, LinDA = 50),
      nperms_sparse = 50)
  )

  ## The summary statistics of each method are in their own file, and the model
  ## object of each method is saved under the name the figure scripts read.
  SUMMARY_FILE <- c(SMESH    = "Summary_stat_SMESH.Rdata",
                    ANCOMBC2 = "Summary_stat_ancombc2.Rdata",
                    MaAsLin3 = "Summary_stat_MaAsLin3.Rdata",
                    LinDA    = "Summary_stat_LinDA.Rdata")
  MODEL_NAME   <- c(SMESH    = "SMESH_model",
                    ANCOMBC2 = "ANCOMBC2_model",
                    MaAsLin3 = "MaAsLin2_model",   # the name the figure scripts read
                    LinDA    = "LinDA_model")

  ## ---- inputs -----------------------------------------------------------------
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 4)
    stop("need <application> <G> <method> <s>, e.g.\n",
         "  Rscript Analysis/4_real_data_analysis.R HGMT 4 SMESH 100")
  print(args)

  app    <- args[1]
  G      <- as.numeric(args[2])
  method <- args[3]
  s      <- as.numeric(args[4])

  if (!app %in% names(APPS))
    stop("unknown application '", app, "'; choose ", paste(names(APPS), collapse = ", "))
  if (!method %in% c(names(SUMMARY_FILE), "SKM", "SHC"))
    stop("unknown method '", method, "'; choose ",
         paste(c(names(SUMMARY_FILE), "SKM", "SHC"), collapse = ", "))

  cfg <- APPS[[app]]
  if (!dir.exists("utility"))
    stop("run this from the project root, e.g. Rscript Analysis/4_real_data_analysis.R ...")
  dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)

  out_file <- file.path(cfg$out_dir, paste0("Model", G, "_", method, "_s", s, ".Rdata"))

  #' Load one method's summary statistics and return them under a common name.
  #' SKM and SHC cluster the PALM z-scores, so they read the SMESH file too.
  load_summaries <- function(which_method) {
    f <- file.path(cfg$data_dir, SUMMARY_FILE[[which_method]])
    if (!file.exists(f)) stop("missing summary statistics: ", f)
    e <- new.env(); load(f, envir = e)
    get(cfg$objects[[which_method]], envir = e)
  }

  message(app, " | G = ", G, " | method = ", method, " | s = ", s,
          if (s >= 100) "  (all contexts)" else "  (leave-one-context-out)",
          if (method %in% names(SUMMARY_FILE)) paste0(" | ", SUPPORT_IC) else "")


# =============================================================================
#  SMESH on the PALM summaries and on the three alternative input summaries
# =============================================================================
#  Identical call in every case; only the summaries, the number of random starts
#  and the name the object is saved under differ.

  if (method %in% names(SUMMARY_FILE)) {

    source(SMESH_SRC)

    summary_stats <- load_summaries(method)
    ## Put every method's contexts in the order of the PALM summaries, so that
    ## `s` holds out the same context whatever the method (the colorectal PALM
    ## file is ordered by stage, the files of the other methods by study).
    ref <- names(load_summaries("SMESH"))
    stopifnot(setequal(names(summary_stats), ref))
    summary_stats <- summary_stats[ref]

    fit <- smesh_fit(summary.stats = summary_stats[-s],
                     G          = G,
                     nstart     = cfg$nperm[[method]],
                     support.ic = SUPPORT_IC,
                     verbose    = TRUE)

    assign(MODEL_NAME[[method]], fit)
    save(list = MODEL_NAME[[method]], file = out_file)


# =============================================================================
#  SKM + FE and SHC + FE
# =============================================================================
#  Two-step alternatives: cluster the contexts on their PALM association
#  z-scores first, then a fixed-effect meta-analysis runs within each cluster
#  (that second step is 6_comparison_models.R).  Only the clustering is done
#  here, and only `tab` is saved.

  } else {

    summary_stats <- load_summaries("SMESH")

    ## beta_summary: taxa x contexts (z-scores).  sparcl cannot take missing
    ## values, so a feature a context could not estimate is entered as 0.
    feature_ID <- unique(unlist(sapply(summary_stats[-s],
                                       function(d) rownames(d$est)[!is.na(d$est)])))
    beta_summary <- matrix(NA, nrow = length(feature_ID), ncol = length(summary_stats[-s]),
                           dimnames = list(feature_ID, names(summary_stats[-s])))
    for (d in names(summary_stats)[-s]) {
      beta_summary[feature_ID, d] <-
        summary_stats[[d]]$est[feature_ID, 1] / summary_stats[[d]]$stderr[feature_ID, 1]
    }
    beta_summary[is.na(beta_summary)] <- 0
    X <- t(beta_summary)   # contexts x taxa

    set.seed(123)

    if (G <= 1) {
      cl <- rep(1L, nrow(X))

    } else if (method == "SKM") {
      ## The permutation step only picks the L1 bound; the clustering itself is
      ## done at the requested G.
      w_skm <- KMeansSparseCluster.permute(X, K = G, nperms = cfg$nperms_sparse,
                                           silent = TRUE)$bestw
      cl <- KMeansSparseCluster(X, K = G, wbounds = w_skm)[[1]]$Cs

    } else {   ## SHC
      w_shc <- HierarchicalSparseCluster.permute(X, nperms = cfg$nperms_sparse)$bestw
      cl    <- cutree(HierarchicalSparseCluster(X, wbound = w_shc)$hc, k = G)
    }
    names(cl) <- rownames(X)

    tab <- tibble::tibble(cluster = cl, study = names(cl))
    save(tab, file = out_file)
  }

  message("written: ", out_file)
