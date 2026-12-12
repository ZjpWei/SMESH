# ============================================================================
#   1_simulation_stage1.R  --  stage 1 simulations, benchmark methods
# ============================================================================
#  One replicate of the stage-1 simulation: build semi-synthetic studies from
#  the colorectal template, then compare SMESH against True-cluster FE,
#  SKM + FE, SHC + FE and Melody on the same data.
#
#  Stage 2 varies the input summary statistics instead
#  (Analysis/2_simulation_stage2.R); both stages simulate the same data for a
#  given replicate.  The shared parts are in utility/simulation.R.
#
#  Usage, from the project root:
#      Rscript Analysis/1_simulation_stage1.R <s> <Ka.per> <pos.pt> <u> <scenario>
#      Rscript Analysis/1_simulation_stage1.R 1 0.4 0.6 0 3
#
#    s         replicate number, 1..50
#    Ka.per    proportion of the features that are true signatures
#              {0.1, 0.2, 0.3, 0.4}
#    pos.pt    probability that a signature has a positive effect, 0.6
#    u         not used; part of the file name
#    scenario  scenario id, 1..5
#
#  Methods; all but Melody use the same PALM summary statistics:
#    SMESH            at the true G (1, 2, 3, 2 and 3 in scenarios 1 to 5)
#    True-cluster FE  fixed-effect meta-analysis within each true cluster
#    SKM + FE         sparse k-means at the true G, then fixed-effect
#    SHC + FE         sparse hierarchical clustering at the true G, then
#                     fixed-effect
#    Melody           one fixed-effect model over all studies, on its own
#                     summary statistics (miMeta::melody.get.summary())
#  The fixed-effect meta-analysis is fe_fit() (utility/smesh_miMeta.R), the
#  l0-penalized selection of SMESH with one cluster.
#
#  Output: Simulation/Sim_CRC_stage1/res_Ka<Ka.per>_pos<pos.pt>_u<u>_scenario<scenario>_s<s>.Rdata
#    result_mat  one row per method: G, GIC, G_hat, ARI and
#                study-wise precision, recall and F1, overall and by sharing
#                type, with the numbers of studies averaged (see score_fit())
#    selected    per method the cluster-level effects and the assignment of
#                the studies, so the scores can be recomputed without
#                refitting
#    truth       true clusters, true active cluster sets and the features
#                each study can estimate
# ============================================================================

  rm(list = ls())

  library("PALM")
  library("sparcl")
  library("mclust")

  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 5)
    stop("need <s> <Ka.per> <pos.pt> <u> <scenario>, e.g.\n",
         "  Rscript Analysis/1_simulation_stage1.R 1 0.4 0.6 0 3")
  print(args)

  s        <- as.numeric(args[1])
  Ka.per   <- as.numeric(args[2])
  pos.pt   <- as.numeric(args[3])
  u        <- as.numeric(args[4])
  scenario <- as.numeric(args[5])

  ## ---- paths, relative to the project root -----------------------------------
  if (!dir.exists("utility"))
    stop("run this from the project root, e.g. Rscript Analysis/1_simulation_stage1.R ...")

  out_dir <- "./Simulation/Sim_CRC_stage1"
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  data.loc <- file.path(out_dir, paste0("res_Ka", Ka.per, "_pos", pos.pt, "_u", u,
                                        "_scenario", scenario, "_s", s, ".Rdata"))

  ## Template: the 26 colorectal strata of the real-data analysis, written by
  ## Analysis/0_preprocessing.R.
  template <- "./Simulation/Data/CRC_template.Rdata"
  if (!file.exists(template)) stop("no template at ", template, "; run Analysis/0_preprocessing.R first")
  load(template)

  source("./utility/smesh_miMeta.R")   # fe_fit(); checks the installed miMeta
  source("./utility/simulation.R")     # simulate_data(), score_fit(), ...


# ============================================================================
#  Data and summary statistics
# ============================================================================

  sim <- simulate_data(s, Ka.per, pos.pt, scenario, otu_data_sp)
  evaluable <- evaluable_sets(sim$rel.abd)
  G <- max(sim$cluster)

  ## PALM and Melody are given each study's evaluable features, with their own
  ## prevalence filter off.
  tables <- evaluable_tables(sim$rel.abd, evaluable)
  ci     <- interest_of(sim$covariate.interest, tables)
  null.obj <- PALM::palm.null.model(feature.counts = tables, prev.filter = 0)
  summary.stat.obj <- PALM::palm.get.summary(null.obj = null.obj,
                                             covariate.interest = ci,
                                             correct = "tune")

  result <- list(); selected <- list()


# ============================================================================
#  SMESH, at the true G
# ============================================================================

  fit <- smesh_score(summary.stat.obj, sim, evaluable, "SMESH", G = G)
  result$SMESH   <- fit$result
  selected$SMESH <- fit$fit


# ============================================================================
#  True-cluster FE, SKM + FE, SHC + FE
# ============================================================================

  ## Study x feature z-scores for the sparse clustering; a feature a study
  ## cannot estimate enters as 0.
  feature_ID <- sort(unique(unlist(lapply(summary.stat.obj, function(d) {
    rownames(d$est)[!is.na(d$est[, 1])]
  }))))
  X <- t(vapply(summary.stat.obj, function(d) {
    z <- setNames(rep(0, length(feature_ID)), feature_ID)
    ok <- intersect(feature_ID, rownames(d$est)[!is.na(d$est[, 1])])
    z[ok] <- d$est[ok, 1] / d$stderr[ok, 1]
    z
  }, numeric(length(feature_ID))))

  set.seed(s + 2026)
  cl_skm <- if (G <= 1) setNames(rep(1L, nrow(X)), rownames(X)) else {
    w <- KMeansSparseCluster.permute(X, K = G, nperms = 50, silent = TRUE)$bestw
    setNames(KMeansSparseCluster(X, K = G, wbounds = w)[[1]]$Cs, rownames(X))
  }

  set.seed(s + 2026)
  cl_shc <- if (G <= 1) setNames(rep(1L, nrow(X)), rownames(X)) else {
    w <- HierarchicalSparseCluster.permute(X, nperms = 50)$bestw
    setNames(cutree(HierarchicalSparseCluster(X, wbound = w)$hc, k = G), rownames(X))
  }

  clusterings <- list("True-cluster FE" = sim$cluster, "SKM + FE" = cl_skm, "SHC + FE" = cl_shc)
  for (m in names(clusterings)) {
    cl <- clusterings[[m]]
    E  <- fe_effects(summary.stat.obj, cl)
    a  <- setNames(as.character(cl), names(cl))
    result[[m]]   <- cbind(method = m, G = G, gic = NA_real_, score_fit(E, a, sim, evaluable))
    selected[[m]] <- list(effects = E, assign = a)
  }


# ============================================================================
#  Melody
# ============================================================================

  null.obj2 <- miMeta::melody.null.model(feature.counts = tables, prev.filter = 0)
  summary.stat.obj2 <- miMeta::melody.get.summary(null.obj = null.obj2,
                                                  covariate.interest = ci)

  ## Melody's search draws random step lengths; seeding makes it reproducible.
  set.seed(s + 2026)
  Melody_mod <- miMeta::melody.meta.summary(summary.stats = summary.stat.obj2,
                                            output.best.one = TRUE)

  ## One cluster: every selected feature is all-cluster shared.  Melody does not
  ## estimate context-dependent signatures, so those scores are left empty.
  cf <- Melody_mod$disease$coef
  E  <- matrix(cf, ncol = 1, dimnames = list(names(cf), "1"))
  a  <- setNames(rep("1", length(sim$cluster)), names(sim$cluster))
  sc <- score_fit(E, a, sim, evaluable)
  sc[grepl("_het$", names(sc))] <- NA
  sc$ARI <- NA
  result$Melody   <- cbind(method = "Melody", G = NA_real_, gic = NA_real_, sc)
  selected$Melody <- list(effects = E, assign = a)


# ============================================================================
#  Output
# ============================================================================

  result_mat <- do.call(rbind, result)
  rownames(result_mat) <- NULL
  truth <- list(cluster = sim$cluster, active = sim$active, evaluable = evaluable)

  save(result_mat, selected, truth, file = data.loc)
  message("written: ", data.loc)
