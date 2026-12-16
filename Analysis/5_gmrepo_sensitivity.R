# =============================================================================
#   5_gmrepo_sensitivity.R  --  pan-disease sensitivity analyses
# =============================================================================
#  Two checks on the pan-disease (GMrepo) result, each running the whole
#  pipeline with one thing changed and everything else held fixed:
#
#    taxonomy   counts aggregated to GENUS instead of species.  Tests whether
#               the clustering survives a coarser taxonomic resolution.
#    filtering  species level, but with a different feature filter: a species
#               must pass in more than X of the 12 diseases (the main analysis
#               asks for more than 8; X = 3 unless given).  Tests whether the
#               result depends on the feature-inclusion cutoff.
#
#  Both feed panel D of Supplementary Figure S3 (Rscript/FigureS3.R), which
#  reports the ARI between each sensitivity clustering and the main one.
#
#  The two checks differ only in their inputs and output names (the ANALYSES
#  table below) and in their feature rule (section 1).
#
#  Pipeline, with the rule of the main analysis (Analysis/3_summary_statistics.R):
#    1. FILTER FIRST: the analysis features are decided from prevalence alone
#         filtering  species with prevalence > 10% in at least one project of a
#                    disease, for more than X diseases
#         taxonomy   the genera of the main analysis species (prevalence > 10%
#                    in more than 8 diseases), through the NCBI lineage lookup,
#                    so the two resolutions stay comparable
#       every count table is reduced to them, and a sample with no read in any
#       of them, or in those its project can estimate, is removed
#    2. per project-disease summary statistics (beta-hat, SE) of the four
#       back-ends.  Every back-end is given, for each project-disease, the
#       analysis features with prevalence above 10% there, with its own feature
#       filters switched off; PALM is given the sequencing depth of the full
#       table and its shifts are tuned jointly over all projects
#    3. PALM meta-analysis within each disease -> context-level summaries
#    4. structure-learning meta-analysis at a FIXED G = 2
#
#  Methods: SMESH-PALM, SMESH-ANCOMBC2, SMESH-LinDA, SMESH-MaAsLin3 (all four
#  are SMESH run on different summary statistics), plus SKM+FE and SHC+FE,
#  which cluster the same context-level summaries with sparse k-means / sparse
#  hierarchical clustering and then fit a fixed-effect model per cluster.
#  Repeated samples and absolute-abundance scaling are handled as in
#  3_summary_statistics.R: participant grouping for PALM, a participant random
#  intercept for ANCOM-BC2, LinDA and MaAsLin3, and MaAsLin3 coefficients minus
#  their median.
#
#  Usage, from the project root:
#      Rscript Analysis/5_gmrepo_sensitivity.R <analysis> [X] [stats | fit <input>]
#      Rscript Analysis/5_gmrepo_sensitivity.R taxonomy
#      Rscript Analysis/5_gmrepo_sensitivity.R filtering
#      Rscript Analysis/5_gmrepo_sensitivity.R filtering 4
#      Rscript Analysis/5_gmrepo_sensitivity.R taxonomy stats
#      Rscript Analysis/5_gmrepo_sensitivity.R taxonomy fit SMESH
#      Rscript Analysis/5_gmrepo_sensitivity.R filtering stats
#      Rscript Analysis/5_gmrepo_sensitivity.R filtering fit SMESH
#
#  Panel D of Figure S3 uses the first two: the taxonomy check, and the
#  filtering check at X = 3 (345 species).
#
#  X, for the filtering check only, is the number of diseases a species must
#  pass in more than (0 to 11, not the main analysis's 8; default 3).  The
#  numbers of species kept are 580, 431, 382, 345, 319, 296, 273, 255, (234),
#  202, 188 and 150 for X = 0, ..., 11.  Every output name of the filtering
#  check carries X.
#
#  With `stats` the run stops once the summary statistics are written (the first
#  checkpoint), which is all the cluster jobs that fit the models need.  With
#  `fit <input>` (SMESH, ANCOMBC2, LinDA or MaAsLin3) it makes only that SMESH
#  fit from the checkpoint, writes it to GMrepo_analysis/GMrepo_sens and stops.
#
#  The run is checkpointed twice, after the summary statistics (about 10 min at
#  genus level, 55 min at species level) and after the four SMESH fits.  Both
#  checkpoints are resumed automatically when present; delete them to force a
#  stage to recompute.
#
#  The four SMESH fits use 100 random starts each, as in the main pan-disease
#  analysis (Analysis/4_real_data_analysis.R).  They are run as cluster jobs
#  with `fit <input>`, one per input, each writing
#      GMrepo_analysis/GMrepo_sens/<run>_<input>.Rdata
#  with <run> = taxonomy or filtering_X<X>.
#  Without the fits checkpoint, those four files are read and checked when all
#  are present; otherwise the fits are made here.
#
#  Every SMESH fit, and the fixed-effect fits of SKM + FE and SHC + FE, use the
#  information criterion SUPPORT_IC, the one of Analysis/4_real_data_analysis.R.
#  A fit read from a cluster job or from the fits checkpoint that was made with
#  another criterion stops the run; the summary-statistics checkpoint does not
#  depend on it.
# =============================================================================

  rm(list = ls())

  library(dplyr)
  library(sparcl)

  set.seed(2026)

  ## ---- per-analysis settings --------------------------------------------------
  ## Inputs and output names of the two checks.
  ANALYSES <- list(
    taxonomy = list(
      unit        = "genera",
      inputs      = c(rel.abd            = "rel.abd_genus.rds",
                      covariate.interest = "covariate.interest_genus.rds",
                      covariate.adjust   = "covariate.adjust_genus.rds",
                      cluster            = "cluster_genus.rds"),
      out_all     = "res_genus_G2.Rdata",
      ## second file, with summary_stat_meta_filter and SMESH_model only
      out_comp    = "res_genus.Rdata",
      ckpt_stats  = "res_genus_summary_stats.Rdata",
      ckpt_fits   = "res_genus_smesh_fits.Rdata",
      maaslin_out = "MaAsLin3_genus",
      X           = NULL),
    filtering = list(
      unit        = "species",
      inputs      = c(rel.abd            = "rel.abd.rds",
                      covariate.interest = "covariate.interest.rds",
                      covariate.adjust   = "covariate.adjust.rds",
                      cluster            = "cluster.rds"),
      ## "%d" is replaced by X
      out_all     = "res_species_X%d_G2.Rdata",
      out_comp    = NULL,
      ckpt_stats  = "res_species_X%d_summary_stats.Rdata",
      ckpt_fits   = "res_species_X%d_smesh_fits.Rdata",
      maaslin_out = "MaAsLin3_X%d",
      X           = 3)   # keep species that pass in MORE than X diseases
  )

  ## ---- inputs -----------------------------------------------------------------
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1)
    stop("need <analysis>, one of: ", paste(names(ANALYSES), collapse = ", "), "\n",
         "  Rscript Analysis/5_gmrepo_sensitivity.R taxonomy")
  analysis <- args[1]
  if (!analysis %in% names(ANALYSES))
    stop("unknown analysis '", analysis, "'; choose ",
         paste(names(ANALYSES), collapse = ", "))

  if (!dir.exists("utility") || !dir.exists("GMrepo_analysis"))
    stop("run this from the project root, e.g. Rscript Analysis/5_gmrepo_sensitivity.R taxonomy")

  cfg  <- ANALYSES[[analysis]]
  mode <- args[-1]          # [X], then `stats`, `fit <input>` or nothing

  ## The filtering check takes X as its first optional argument and puts it in
  ## every output name.
  if (analysis == "filtering") {
    if (length(mode) && grepl("^[0-9]+$", mode[1])) {
      cfg$X <- as.integer(mode[1])
      mode  <- mode[-1]
    }
    if (cfg$X > 11 || cfg$X == 8)
      stop("X must be 0 to 11 and not 8, the main analysis")
    for (k in c("out_all", "ckpt_stats", "ckpt_fits", "maaslin_out"))
      cfg[[k]] <- sprintf(cfg[[k]], cfg$X)
  }
  run_name   <- if (analysis == "filtering") paste0("filtering_X", cfg$X) else analysis

  ## Random starts of each SMESH fit, as in the main pan-disease analysis.
  nstart <- 100
  stats_only <- length(mode) >= 1 && identical(mode[1], "stats")

  base_dir <- "./GMrepo_analysis/Sensitivity"  # sensitivity results and checkpoints
  proc_dir <- "./GMrepo_analysis/Data"  # processed objects from 0_preprocessing.R
  raw_dir  <- "./Data/GMrepo"           # raw download and lookup tables
  out_all  <- file.path(base_dir, cfg$out_all)
  out_comp <- if (is.null(cfg$out_comp)) NULL else file.path(base_dir, cfg$out_comp)

  G           <- 2      # fixed for every method
  SUPPORT_IC  <- "EBIC" # information criterion of every fit, as in 4_real_data_analysis.R
  prev_cut    <- 0.1    # within-dataset prevalence filter
  MAIN_X      <- 8      # the main analysis: species that pass in MORE than 8 diseases
  X           <- cfg$X  # NULL for the taxonomy check, which uses a lookup instead
  fit_dir     <- "./GMrepo_analysis/GMrepo_sens"   # the four fits, when run as cluster jobs
  maaslin_out <- file.path(base_dir, cfg$maaslin_out)

  dir.create(base_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(maaslin_out, showWarnings = FALSE, recursive = TRUE)

  ckpt_stats <- file.path(base_dir, cfg$ckpt_stats)
  ckpt_fits  <- file.path(base_dir, cfg$ckpt_fits)

  ## The summary statistics each SMESH fit takes, and the object the fit is saved
  ## under (the MaAsLin3 fit is saved as MaAsLin2_model, the name the figure
  ## scripts read).
  INPUT_OBJECT <- c(SMESH    = "summary_stat_meta_filter",
                    ANCOMBC2 = "summary_stat_meta_filter_ancombc2",
                    MaAsLin3 = "summary_stat_meta_filter_MaAsLin3",
                    LinDA    = "summary_stat_meta_filter_Linda")
  MODEL_OBJECT <- c(SMESH = "SMESH_model", ANCOMBC2 = "ANCOMBC2_model",
                    MaAsLin3 = "MaAsLin2_model", LinDA = "LinDA_model")

  ## `fit <input>`: one SMESH fit from the summary-statistics checkpoint.
  if (length(mode) >= 1 && identical(mode[1], "fit")) {
    m <- if (length(mode) >= 2) mode[2] else ""
    if (!m %in% names(MODEL_OBJECT))
      stop("need `fit <input>` with <input> one of ", paste(names(MODEL_OBJECT), collapse = ", "))
    if (!file.exists(ckpt_stats))
      stop("no summary statistics at ", ckpt_stats, "; run with `stats` first")
    load(ckpt_stats)
    source("./utility/smesh_miMeta.R")   # miMeta::smesh.summary(), in the saved layout
    message(analysis, " sensitivity | SMESH fit of ", m, " | G = ", G, " | random starts = ", nstart,
            " | ", SUPPORT_IC)
    assign(MODEL_OBJECT[[m]],
           smesh_fit(summary.stats = get(INPUT_OBJECT[[m]]), G = G, nstart = nstart,
                     support.ic = SUPPORT_IC, verbose = TRUE))
    dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)
    out <- file.path(fit_dir, paste0(run_name, "_", m, ".Rdata"))
    save(list = MODEL_OBJECT[[m]], file = out)
    message("written: ", out)
    quit(save = "no")
  }

  message(analysis, " sensitivity | unit = ", cfg$unit, " | G = ", G,
          " | random starts = ", nstart, " | ", SUPPORT_IC,
          if (!is.null(X)) paste0(" | X = ", X) else "")

  rel.abd            <- readRDS(file.path(proc_dir, cfg$inputs[["rel.abd"]]))
  covariate.interest <- readRDS(file.path(proc_dir, cfg$inputs[["covariate.interest"]]))
  covariate.adjust   <- readRDS(file.path(proc_dir, cfg$inputs[["covariate.adjust"]]))
  cluster            <- readRDS(file.path(proc_dir, cfg$inputs[["cluster"]]))

  studies <- names(rel.abd)

  ## study key "<project_id>_<disease_mesh>" -> disease name, so studies of the
  ## same disease can be meta-analysed together.
  project_summary <- openxlsx::read.xlsx(file.path(proc_dir, "GMrepo_project_summary.xlsx"))
  mesh_to_disease <- unique(project_summary[, c("disease_mesh", "disease_name")])
  disease_info <- setNames(
    mesh_to_disease$disease_name[match(sub("^.*_", "", studies), mesh_to_disease$disease_mesh)],
    studies
  )
  stopifnot(!anyNA(disease_info))
  diseases <- unique(disease_info)


# =============================================================================
#  Helpers
# =============================================================================

  ## Counts, model terms and participants for one project-disease: the analysis
  ## features with prevalence above 10% in it, the table every back-end is
  ## given.  `subject` is NULL where the samples are independent.
  dataset_of <- function(d) {
    Y    <- rel.abd[[d]]
    keep <- colMeans(Y != 0) > prev_cut & apply(Y, 2, var) > 0
    Y    <- Y[, keep, drop = FALSE]

    meta <- data.frame(disease = as.integer(covariate.interest[[d]][, 1]),
                       row.names = rownames(covariate.interest[[d]]))
    adj <- as.data.frame(covariate.adjust[[d]])
    if (ncol(adj) > 0) meta <- cbind(meta, adj[rownames(meta), , drop = FALSE])
    stopifnot(!"subject" %in% names(meta))

    list(Y = Y, meta = meta[rownames(Y), , drop = FALSE],
         subject = if (is.null(cluster[[d]])) NULL else factor(cluster[[d]][rownames(Y)]))
  }

  ## Fixed terms of a dataset's model; with participants, the participant joins
  ## the metadata and `random` is the term of its random intercept.
  model_of <- function(dat) {
    fixed <- paste(colnames(dat$meta), collapse = " + ")
    if (!is.null(dat$subject)) dat$meta$subject <- dat$subject
    list(meta = dat$meta, fixed = fixed,
         random = if (is.null(dat$subject)) NULL else "(1 | subject)")
  }

  ## An empty (est, stderr) pair on the full feature universe, so every dataset
  ## returns the same shape regardless of which features it could fit.
  empty_sums <- function(features, n) {
    m <- matrix(NA_real_, length(features), 1, dimnames = list(features, "disease"))
    list(est = m, stderr = m, n = n)
  }

  ## PALM meta-analysis of the per-dataset summaries, within each disease.
  meta_by_disease <- function(sums, n_by_study) {
    out <- list()
    for (dty in diseases) {
      keep <- names(sums)[disease_info[names(sums)] == dty]
      res  <- PALM::palm.meta.summary(summary.stats = sums[keep])
      out[[dty]] <- list(
        est    = matrix(res$disease$coef, ncol = 1,
                        dimnames = list(res$disease$feature, "disease")),
        stderr = matrix(res$disease$stderr, ncol = 1,
                        dimnames = list(res$disease$feature, "disease")),
        n      = sum(n_by_study[keep])
      )
    }
    out
  }

  ## Blank out features outside the analysis features, so every method is fitted
  ## on the same features.
  mask_to <- function(meta_sums, features) {
    lapply(meta_sums, function(s) {
      drop <- setdiff(rownames(s$est), features)
      if (length(drop)) {
        s$est[drop, "disease"]    <- NA
        s$stderr[drop, "disease"] <- NA
      }
      s
    })
  }


# =============================================================================
#  1. The analysis features, decided first, and the tables reduced to them
# =============================================================================

  ## Features with prevalence > 10% in at least one project of a disease, for
  ## more than `X` diseases.
  pool_by_prevalence <- function(tabs, X) {
    feats <- sort(unique(unlist(lapply(tabs, colnames))))
    passes <- sapply(tabs, function(Y) {
      p <- setNames(numeric(length(feats)), feats)
      p[colnames(Y)] <- colMeans(Y != 0)
      p > prev_cut
    })
    n_dis <- rowSums(sapply(diseases, function(dty)
      rowSums(passes[, disease_info[colnames(passes)] == dty, drop = FALSE]) > 0))
    names(n_dis)[n_dis > X]
  }

  if (analysis == "filtering") {

    ## the one thing this check changes: X in place of 8
    pool <- pool_by_prevalence(rel.abd, X)
    message("analysis species: ", length(pool), "  (prevalence > 10% in more than ", X, " diseases)")

  } else {

    ## The genera implied by the species set of the main analysis, mapped through
    ## the NCBI lineage (not by parsing species names - "[Clostridium] symbiosum"
    ## is genus Otoolea).  Using the species-level set keeps the two resolutions
    ## comparable rather than each picking its own features.
    species_tabs <- readRDS(file.path(proc_dir, "rel.abd.rds"))
    stopifnot(identical(names(species_tabs), studies))
    main_species   <- pool_by_prevalence(species_tabs, MAIN_X)
    genus_lookup   <- read.csv(file.path(raw_dir, "taxon_id_genus_lookup.csv"),
                               stringsAsFactors = FALSE, colClasses = "character")
    taxid_to_genus <- setNames(genus_lookup$genus_name, genus_lookup$species_taxon_id)
    dense_genus <- taxid_to_genus[sub(".*\\[(\\d+)\\]$", "\\1", main_species)]
    dense_genus[is.na(dense_genus) | dense_genus == ""] <- "Unclassified"
    pool <- sort(unique(unname(dense_genus)))
    message("analysis genera: ", length(pool), "  (the genera of the ", length(main_species),
            " main analysis species)")
  }

  ## Reduce every table to the analysis features.  The sequencing depth is kept
  ## from the full table and passed to PALM, so removing a feature does not
  ## change the relative abundance of the ones that stay.
  depth <- list()
  for (d in studies) {
    Y     <- rel.abd[[d]]
    full  <- rowSums(Y)                                   # depth over ALL features
    Y     <- Y[, intersect(colnames(Y), pool), drop = FALSE]
    ## A sample with no read in any analysis feature has no relative abundance to
    ## analyse, so it leaves, for every method; so does a sample with no read in
    ## the analysis features this project can estimate (see dataset_of()).
    empty <- rowSums(Y) == 0
    if (any(empty))
      message("  ", d, ": ", sum(empty), " sample(s) with no reads in the analysis features removed (",
              paste(rownames(Y)[empty], collapse = ", "), ")")
    Yk  <- Y[!empty, , drop = FALSE]
    est <- colMeans(Yk != 0) > prev_cut & apply(Yk, 2, var) > 0
    none <- !empty & rowSums(Y[, est, drop = FALSE]) == 0
    if (any(none))
      message("  ", d, ": ", sum(none), " sample(s) with no reads in the features this project can estimate removed (",
              paste(rownames(Y)[none], collapse = ", "), ")")
    empty <- empty | none
    keep <- rownames(Y)[!empty]
    rel.abd[[d]] <- Y[keep, , drop = FALSE]
    depth[[d]]   <- full[keep]
    stopifnot(identical(rownames(covariate.interest[[d]]), names(full)))
    covariate.interest[[d]] <- covariate.interest[[d]][keep, , drop = FALSE]
    if (!is.null(covariate.adjust[[d]])) covariate.adjust[[d]] <- covariate.adjust[[d]][keep, , drop = FALSE]
    if (!is.null(cluster[[d]]))          cluster[[d]]          <- cluster[[d]][keep]
  }


# =============================================================================
#  2. Summary statistics on the reduced tables
# =============================================================================
#  The differential-abundance stage is the expensive part, so it is checkpointed
#  at the end of this section and skipped when that file already exists.

if (!file.exists(ckpt_stats)) {

  n_by_study       <- vapply(studies, function(d) nrow(rel.abd[[d]]), numeric(1))
  feature_universe <- sort(unique(unlist(lapply(rel.abd, colnames))))

  ## ---- ANCOM-BC2 -------------------------------------------------------------
  message("[1/4] ANCOM-BC2 summary statistics")
  source("./utility/ancombc.R")
  summary_stat_ANCOMBC2 <- lapply(studies, function(d) {
    dat <- dataset_of(d)
    mod <- model_of(dat)
    s   <- empty_sums(feature_universe, nrow(dat$Y))
    fit <- try(ancombc.fun(feature.table = t(dat$Y), meta = mod$meta,
                           formula = mod$fixed,
                           adjust.method = "fdr", group = NULL,
                           subject = if (is.null(mod$random)) NULL else "subject",
                           method = "ancombc2"), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      ok <- fit$res$passed_ss_disease
      s$est[fit$res$taxon[ok], 1]    <- fit$res$lfc_disease[ok]
      s$stderr[fit$res$taxon[ok], 1] <- fit$res$se_disease[ok]
    }
    s
  })
  names(summary_stat_ANCOMBC2) <- studies

  ## ---- MaAsLin3 --------------------------------------------------------------
  message("[2/4] MaAsLin3 summary statistics")
  summary_stat_MaAsLin3 <- lapply(studies, function(d) {
    dat <- dataset_of(d)
    mod <- model_of(dat)
    s   <- empty_sums(feature_universe, nrow(dat$Y))
    fit <- try(maaslin3::maaslin3(
      input_data = t(dat$Y), input_metadata = mod$meta,
      output = file.path(maaslin_out, d),
      formula = paste(c(paste("~", mod$fixed), mod$random), collapse = " + "),
      normalization = "TSS", transform = "LOG",
      min_abundance = 0, min_prevalence = 0, zero_threshold = 0, min_variance = 0,
      augment = TRUE,
      standardize = FALSE, max_significance = 0.1,
      median_comparison_abundance = TRUE, median_comparison_prevalence = FALSE,
      subtract_median = TRUE,
      max_pngs = 0, save_models = FALSE,
      plot_summary_plot = FALSE, plot_associations = FALSE), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      ## one row per feature and model term; keep the disease term only
      r <- fit$fit_data_abundance$results %>%
        filter(metadata == "disease", !is.na(coef), !is.na(stderr))
      s$est[r$feature, 1]    <- r$coef
      s$stderr[r$feature, 1] <- r$stderr
    }
    s
  })
  names(summary_stat_MaAsLin3) <- studies

  ## ---- LinDA -----------------------------------------------------------------
  message("[3/4] LinDA summary statistics")
  summary_stat_LinDA <- lapply(studies, function(d) {
    dat <- dataset_of(d)
    ## linda() stops on a sample with no reads in the retained features, and the
    ## dataset would then silently contribute no estimate; leave such samples out
    ## (as 3_summary_statistics.R does).
    ok  <- rowSums(dat$Y) > 0
    dat <- list(Y = dat$Y[ok, , drop = FALSE], meta = dat$meta[ok, , drop = FALSE],
                subject = if (is.null(dat$subject)) NULL else droplevels(dat$subject[ok]))
    mod <- model_of(dat)
    s   <- empty_sums(feature_universe, nrow(dat$Y))
    fit <- try(MicrobiomeStat::linda(
      feature.dat = t(dat$Y), meta.dat = mod$meta,
      formula = paste(c(paste("~", mod$fixed), mod$random), collapse = " + "),
      feature.dat.type = "count",
      prev.filter = 0, mean.abund.filter = 0, max.abund.filter = 0,
      adaptive = TRUE, alpha = 0.05), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      o <- fit$output$disease
      s$est[rownames(o), 1]    <- o$log2FoldChange
      s$stderr[rownames(o), 1] <- o$lfcSE
    }
    s
  })
  names(summary_stat_LinDA) <- studies

  ## ---- PALM ------------------------------------------------------------------
  ## Null model on the per-project tables with the depth of the full tables, then
  ## the shifts tuned jointly over all projects.  Both checks tune on their own
  ## features: the shifts depend on the features PALM is given.
  message("[4/4] PALM summary statistics")
  null_model <- PALM::palm.null.model(feature.counts = setNames(lapply(studies, function(d) dataset_of(d)$Y), studies),
                                      covariate.adjust = covariate.adjust,
                                      depth = depth,
                                      prev.filter = 0)

  ## palm.get.summary() silently drops the correction when one feature holds
  ## more than 90% of a project's table; that must not go unnoticed.
  abd <- vapply(null_model, function(x) isTRUE(x$abd), logical(1))
  if (any(abd)) stop("PALM would switch the correction off (dominant feature in: ",
                     paste(names(abd)[abd], collapse = ", "), ")")

  summary_stat_PALM <- PALM::palm.get.summary(null.obj = null_model,
                                              covariate.interest = covariate.interest,
                                              cluster = cluster,
                                              correct = "tune")

  ## ---- context-level summaries ------------------------------------------------
  message("Meta-analysing within disease")
  meta_PALM     <- meta_by_disease(summary_stat_PALM,     n_by_study)
  meta_ANCOMBC2 <- meta_by_disease(summary_stat_ANCOMBC2, n_by_study)
  meta_MaAsLin3 <- meta_by_disease(summary_stat_MaAsLin3, n_by_study)
  meta_LinDA    <- meta_by_disease(summary_stat_LinDA,    n_by_study)

  ## The analysis features were fixed in section 1.  The tables were reduced to
  ## them before any back-end ran, so the mask only guards the saved objects.
  feature_ID <- pool

  summary_stat_meta_filter          <- mask_to(meta_PALM,     feature_ID)
  summary_stat_meta_filter_ancombc2 <- mask_to(meta_ANCOMBC2, feature_ID)
  summary_stat_meta_filter_MaAsLin3 <- mask_to(meta_MaAsLin3, feature_ID)
  summary_stat_meta_filter_Linda    <- mask_to(meta_LinDA,    feature_ID)

  ## Checkpoint before the model fits; delete this file to recompute it.  `X` is
  ## stored for the filtering check only.
  save(list = c("summary_stat_PALM", "summary_stat_ANCOMBC2", "summary_stat_MaAsLin3",
                "summary_stat_LinDA", "summary_stat_meta_filter",
                "summary_stat_meta_filter_ancombc2", "summary_stat_meta_filter_MaAsLin3",
                "summary_stat_meta_filter_Linda", "feature_ID", "disease_info",
                if (analysis == "filtering") "X"),
       file = ckpt_stats)

} else {
  if (stats_only) {
    message(basename(ckpt_stats), " already exists; delete it to recompute")
    quit(save = "no")
  }
  message("resuming from ", basename(ckpt_stats))
  load(ckpt_stats)
}

if (stats_only) {
  message("summary statistics written to ", ckpt_stats, "; stopping before the model fits")
  quit(save = "no")
}


# =============================================================================
#  3. Structure-learning meta-analysis at G = 2
# =============================================================================

  source("./utility/smesh_miMeta.R")   # miMeta::smesh.summary(), in the saved layout

  ## The information criterion a saved fit was made with.
  fit_ic <- function(model) {
    model$disease$support.ic
  }

if (!file.exists(ckpt_fits)) {

  inputs       <- lapply(INPUT_OBJECT, get)
  model_object <- MODEL_OBJECT
  fit_files <- setNames(file.path(fit_dir, paste0(run_name, "_", names(model_object), ".Rdata")),
                        names(model_object))

  if (all(file.exists(fit_files))) {

    ## The fits made as cluster jobs.  Each must be the fit this analysis asks
    ## for: made with SUPPORT_IC, G = 2 and `nstart` random starts, on the
    ## contexts of the summary statistics.
    for (m in names(model_object)) {
      e <- new.env(); load(fit_files[[m]], envir = e)
      obj <- model_object[[m]]
      if (!identical(ls(e), obj)) stop(fit_files[[m]], " should hold exactly one object, ", obj)
      fit <- get(obj, envir = e)$disease
      d   <- fit$smesh$diagnostics
      if (fit_ic(get(obj, envir = e)) != SUPPORT_IC)
        stop(fit_files[[m]], ": fitted with ", fit_ic(get(obj, envir = e)), ", expected ", SUPPORT_IC)
      if (ncol(fit$W) != G)                   stop(fit_files[[m]], ": G is ", ncol(fit$W), ", expected ", G)
      if (length(d$restart_gic) != nstart)    stop(fit_files[[m]], ": ", length(d$restart_gic),
                                                   " random starts, expected ", nstart)
      if (!setequal(rownames(fit$W), names(inputs[[m]])))
        stop(fit_files[[m]], ": contexts differ from the summary statistics")
      assign(obj, get(obj, envir = e))
      message(sprintf("read %-8s clusters %s | GIC %.6f", m,
                      paste(sort(table(fit$smesh$context_assignments$cluster)), collapse = "/"), fit$gic))
    }

  } else {

    for (m in names(model_object)) {
      message("SMESH fit: ", m)
      assign(model_object[[m]],
             smesh_fit(summary.stats = inputs[[m]], G = G, nstart = nstart,
                       support.ic = SUPPORT_IC, verbose = TRUE))
    }
  }

  save(SMESH_model, ANCOMBC2_model, MaAsLin2_model, LinDA_model, file = ckpt_fits)

} else {
  message("resuming from ", basename(ckpt_fits))
  load(ckpt_fits)
  for (obj in MODEL_OBJECT)
    if (fit_ic(get(obj)) != SUPPORT_IC)
      stop(ckpt_fits, ": ", obj, " was fitted with ", fit_ic(get(obj)), ", expected ", SUPPORT_IC,
           "; delete the checkpoint to refit")
}


# =============================================================================
#  4. SKM + FE and SHC + FE
# =============================================================================
#  Both cluster the contexts on their z-score profiles with a sparse method,
#  then fit a fixed-effect meta-analysis within each cluster (fe_fit(), SMESH
#  with one cluster).  K is fixed at G.

  contexts <- names(summary_stat_meta_filter)
  zmat <- vapply(contexts, function(d) {
    s <- summary_stat_meta_filter[[d]]
    z <- s$est[feature_ID, 1] / s$stderr[feature_ID, 1]
    z[!is.finite(z)] <- 0
    z
  }, numeric(length(feature_ID)))
  Xmat <- t(zmat)                     # contexts x features
  storage.mode(Xmat) <- "double"

  ## Sparse k-means, with the L1 bound chosen by the package's permutation rule.
  w_skm  <- KMeansSparseCluster.permute(Xmat, K = G, nperms = 50, silent = TRUE)$bestw
  SKM_tab <- data.frame(
    cluster = as.integer(KMeansSparseCluster(Xmat, K = G, wbounds = w_skm)[[1]]$Cs),
    study   = contexts, row.names = contexts
  )

  ## Sparse hierarchical clustering, cut at G.
  w_shc  <- HierarchicalSparseCluster.permute(Xmat, nperms = 50)$bestw
  SHC_tab <- data.frame(
    cluster = as.integer(cutree(HierarchicalSparseCluster(Xmat, wbound = w_shc)$hc, k = G)),
    study   = contexts, row.names = contexts
  )

  ## Fixed-effect meta-analysis within each cluster; one column of coefficients
  ## per cluster, 0 where the cluster does not select the feature.
  fe_signal <- function(tab) {
    cols <- lapply(sort(unique(tab$cluster)), function(g) {
      fe_fit(summary_stat_meta_filter[tab$study[tab$cluster == g]], support.ic = SUPPORT_IC)
    })
    feats <- Reduce(union, lapply(cols, names))
    out <- vapply(cols, function(cf) {
      v <- setNames(rep(0, length(feats)), feats)
      v[names(cf)] <- cf
      v
    }, numeric(length(feats)))
    rownames(out) <- feats
    out
  }

  SKM_detect <- fe_signal(SKM_tab)
  SHC_detect <- fe_signal(SHC_tab)


# =============================================================================
#  5. Save
# =============================================================================

  save(list = c(
    ## per project-disease summary statistics
    "summary_stat_PALM", "summary_stat_ANCOMBC2", "summary_stat_MaAsLin3", "summary_stat_LinDA",
    ## context-level summaries, masked to the analysis features
    "summary_stat_meta_filter", "summary_stat_meta_filter_ancombc2",
    "summary_stat_meta_filter_MaAsLin3", "summary_stat_meta_filter_Linda",
    ## fitted models at G = 2
    "SMESH_model", "ANCOMBC2_model", "MaAsLin2_model", "LinDA_model",
    "SKM_tab", "SHC_tab", "SKM_detect", "SHC_detect",
    ## bookkeeping
    "feature_ID", "disease_info", "G", "SUPPORT_IC",
    if (analysis == "filtering") "X"),
    file = out_all
  )

  ## The taxonomy check also writes the second file, out_comp.
  if (!is.null(out_comp)) {
    save(summary_stat_meta_filter, SMESH_model, file = out_comp)
    message("saved: ", out_all, " and ", out_comp)
  } else {
    message("saved: ", out_all)
  }
