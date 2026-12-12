# ============================================================================
#   2_simulation_stage2.R  --  stage 2 simulations, all four input summaries
# ============================================================================
#  One replicate of the stage-2 simulation: build semi-synthetic studies from
#  the colorectal template, derive study-level association summaries with the
#  requested method, fit SMESH with G chosen from G_GRID (1 to 5) by the
#  smallest GIC, and score cluster recovery and signature detection of that fit
#  against the truth.
#
#  The data are simulated before the method is chosen, so a given
#  (s, Ka.per, pos.pt, scenario) yields the same data for every method and for
#  stage 1 (Analysis/1_simulation_stage1.R).  The shared parts are in
#  utility/simulation.R.
#
#  Usage, from the project root:
#      Rscript Analysis/2_simulation_stage2.R <s> <Ka.per> <pos.pt> <u> <scenario> <method>
#      Rscript Analysis/2_simulation_stage2.R 1 0.4 0.6 0 3 PALM
#
#    s         replicate number, 1..50
#    Ka.per    proportion of the features that are true signatures
#              {0.1, 0.2, 0.3, 0.4}
#    pos.pt    probability that a signature has a positive effect, 0.6
#    u         not used; part of the file name
#    scenario  scenario id, 1..5
#    method    PALM | ANCOMBC2 | LinDA | MaAsLin3
#
#  Each method is run as in Analysis/3_summary_statistics.R, on each study's
#  evaluable features (evaluable_sets(): prevalence above PREV_FILTER and a
#  count that varies) and with its own feature filters switched off:
#    PALM      correct = "tune"
#    ANCOMBC2  ancombc2(); lfc and se of the features that pass its
#              pseudo-count sensitivity analysis
#    LinDA     linda(), feature.dat.type = "count"; log2FoldChange and lfcSE
#    MaAsLin3  maaslin3(), standardize = FALSE, subtract_median = TRUE; coef
#              and stderr of the abundance model
#
#  Output: Simulation/Sim_CRC_stage2/<method>_res_Ka<Ka.per>_pos<pos.pt>_u<u>_scenario<scenario>_s<s>.Rdata
#    result_mat  one row: the selected G, its GIC, G_hat, ARI and study-wise
#                precision, recall and F1, overall and by sharing type, with
#                the numbers of studies averaged (see score_fit())
#    selected    the cluster-level effects and the assignment of the studies
#                of the selected fit, so the scores can be recomputed without
#                refitting, and the GIC of every candidate G (gic_path)
#    truth       true clusters, true active cluster sets and the features
#                each study can estimate
#    failed      studies whose summary statistics could not be computed (they
#                enter SMESH with no estimates)
# ============================================================================

  rm(list = ls())

  library("PALM")
  library("mclust")

  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 6)
    stop("need <s> <Ka.per> <pos.pt> <u> <scenario> <method>, e.g.\n",
         "  Rscript Analysis/2_simulation_stage2.R 1 0.4 0.6 0 3 PALM")
  print(args)

  s        <- as.numeric(args[1])
  Ka.per   <- as.numeric(args[2])
  pos.pt   <- as.numeric(args[3])
  u        <- as.numeric(args[4])
  scenario <- as.numeric(args[5])
  method   <- args[6]

  FILE_PREFIX <- c(PALM = "palm", ANCOMBC2 = "ancombc2", LinDA = "linda", MaAsLin3 = "maaslin3")
  if (!method %in% names(FILE_PREFIX))
    stop("unknown method '", method, "'; choose PALM, ANCOMBC2, LinDA or MaAsLin3")
  method_label <- paste0("SMESH-", method)

  ## ---- paths, relative to the project root -----------------------------------
  if (!dir.exists("utility"))
    stop("run this from the project root, e.g. Rscript Analysis/2_simulation_stage2.R ...")

  out_dir <- "./Simulation/Sim_CRC_stage2"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  data.loc <- file.path(out_dir, paste0(FILE_PREFIX[[method]], "_res_Ka", Ka.per,
                                        "_pos", pos.pt, "_u", u,
                                        "_scenario", scenario, "_s", s, ".Rdata"))

  ## Template: the 26 colorectal strata of the real-data analysis, written by
  ## Analysis/0_preprocessing.R.
  template <- "./Simulation/Data/CRC_template.Rdata"
  if (!file.exists(template)) stop("no template at ", template, "; run Analysis/0_preprocessing.R first")
  load(template)

  source("./utility/smesh_miMeta.R")   # checks the installed miMeta
  source("./utility/simulation.R")     # simulate_data(), score_fit(), ...


# ============================================================================
#  Data
# ============================================================================

  sim <- simulate_data(s, Ka.per, pos.pt, scenario, otu_data_sp)
  evaluable <- evaluable_sets(sim$rel.abd)
  studies <- names(sim$rel.abd)

  ## An empty (est, stderr) pair over every feature of the replicate.
  features <- rownames(sim$active)
  empty_sums <- function(n) {
    m <- matrix(NA_real_, length(features), 1, dimnames = list(features, "disease"))
    list(est = m, stderr = m, n = n)
  }

  ## A study whose fit fails contributes no estimate; its name is kept in `failed`.
  failed <- character(0)
  attempt <- function(d, expr) {
    out <- try(expr, silent = TRUE)
    if (inherits(out, "try-error")) {
      message(d, ": ", conditionMessage(attr(out, "condition")))
      failed <<- c(failed, d)
      return(NULL)
    }
    out
  }

  ## Counts (samples x features) and group of a study, on its evaluable features.
  tables <- evaluable_tables(sim$rel.abd, evaluable)
  ci     <- interest_of(sim$covariate.interest, tables)
  dataset_of <- function(d) {
    list(Y = tables[[d]],
         meta = data.frame(disease = ci[[d]][, 1], row.names = rownames(tables[[d]])))
  }


# ============================================================================
#  Study-level summary statistics
# ============================================================================

  if (method == "PALM") {

    null.obj <- PALM::palm.null.model(feature.counts = tables, prev.filter = 0)
    sums <- PALM::palm.get.summary(null.obj = null.obj,
                                   covariate.interest = ci,
                                   correct = "tune")

  } else if (method == "ANCOMBC2") {

    source("./utility/ancombc.R")
    sums <- list()
    for (d in studies) {
      dat <- dataset_of(d)
      sm <- empty_sums(nrow(dat$Y))
      fit <- attempt(d, ancombc.fun(feature.table = t(dat$Y), meta = dat$meta,
                                    formula = "disease", adjust.method = "fdr",
                                    group = NULL, subject = NULL, method = "ancombc2"))
      if (!is.null(fit)) {
        ok <- fit$res$passed_ss_disease
        sm$est[fit$res$taxon[ok], 1]    <- fit$res$lfc_disease[ok]
        sm$stderr[fit$res$taxon[ok], 1] <- fit$res$se_disease[ok]
      }
      sums[[d]] <- sm
    }

  } else if (method == "LinDA") {

    sums <- list()
    for (d in studies) {
      dat <- dataset_of(d)
      Y <- t(dat$Y)
      Y <- Y[, colSums(Y) > 0, drop = FALSE]
      sm <- empty_sums(ncol(Y))
      fit <- attempt(d, MicrobiomeStat::linda(feature.dat = Y,
                                              meta.dat = dat$meta[colnames(Y), , drop = FALSE],
                                              formula = "~ disease",
                                              feature.dat.type = "count",
                                              prev.filter = 0,
                                              mean.abund.filter = 0,
                                              max.abund.filter = 0,
                                              adaptive = TRUE,
                                              alpha = 0.05))
      if (!is.null(fit)) {
        o <- fit$output$disease
        sm$est[rownames(o), 1]    <- o$log2FoldChange
        sm$stderr[rownames(o), 1] <- o$lfcSE
      }
      sums[[d]] <- sm
    }

  } else {   ## MaAsLin3

    maaslin_out <- file.path(tempdir(), "maaslin3")
    dir.create(maaslin_out, showWarnings = FALSE, recursive = TRUE)
    sums <- list()
    for (d in studies) {
      dat <- dataset_of(d)
      sm <- empty_sums(nrow(dat$Y))
      fit <- attempt(d, maaslin3::maaslin3(input_data = dat$Y,
                                           input_metadata = dat$meta,
                                           output = file.path(maaslin_out, d),
                                           formula = "~ disease",
                                           normalization = "TSS",
                                           transform = "LOG",
                                           min_abundance = 0,
                                           min_prevalence = 0,
                                           zero_threshold = 0,
                                           min_variance = 0,
                                           augment = TRUE,
                                           standardize = FALSE,
                                           max_significance = 0.1,
                                           median_comparison_abundance = TRUE,
                                           median_comparison_prevalence = FALSE,
                                           subtract_median = TRUE,
                                           max_pngs = 100,
                                           save_models = FALSE))
      if (!is.null(fit)) {
        r <- fit$fit_data_abundance$results
        r <- r[r$metadata == "disease" & !is.na(r$coef) & !is.na(r$stderr), ]
        sm$est[r$feature, 1]    <- r$coef
        sm$stderr[r$feature, 1] <- r$stderr
      }
      sums[[d]] <- sm
    }
  }


# ============================================================================
#  SMESH with G chosen by the smallest GIC, scored
# ============================================================================

  fit <- smesh_score(sums, sim, evaluable, method_label, G = G_GRID)

  result_mat <- fit$result
  rownames(result_mat) <- NULL
  selected <- fit$fit
  truth <- list(cluster = sim$cluster, active = sim$active, evaluable = evaluable)

  save(result_mat, selected, truth, failed, file = data.loc)
  message("written: ", data.loc)
