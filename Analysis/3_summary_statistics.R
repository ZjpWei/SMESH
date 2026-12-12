# =============================================================================
#   3_summary_statistics.R  --  per-context association summaries
# =============================================================================
#  Takes the processed data from 0_preprocessing.R, runs one differential-
#  abundance method per dataset, and writes the Summary_stat_*.Rdata files that
#  4_real_data_analysis.R, 6_comparison_models.R and 7_skm_shc_gap.R read.
#
#  One rule for the three applications and for every method:
#
#    1. FILTER FIRST.  The analysis features are decided before any method runs,
#       from prevalence alone: a feature is kept if its prevalence is above 10%
#       in at least one dataset of a context, in at least X contexts.
#         pan-disease  species, X = 9 of 12 diseases (applied here)
#         pan-tumor    genera, X = 5 of 11 tumour types (applied by 0_preprocessing.R)
#         colorectal   species, X = 23 of 26 strata (applied by 0_preprocessing.R)
#       Every count table is reduced to them.  A sample with no read in any
#       analysis feature, or in those its dataset can estimate, cannot be
#       analysed and is removed for every method.
#    2. THEN THE SUMMARY STATISTICS.  Every method is given, for each dataset, the
#       analysis features with prevalence above 10% and a count that varies in
#       that dataset (`dataset_of()`), so all five methods see the same features
#       and the same samples.  The methods' own feature filters are switched
#       off: PALM and Melody prev.filter = 0, ANCOMBC2 prv_cut = 0 and
#       lib_cut = 0, LinDA prev.filter, mean.abund.filter and
#       max.abund.filter = 0, MaAsLin3 min_abundance, min_prevalence,
#       zero_threshold and min_variance = 0.
#       ANCOMBC2 fits the nonzero counts and reports the features that pass its
#       pseudo-count sensitivity analysis, its check that an estimate does not
#       depend on how the zeros are handled.
#    3. PALM is given the sequencing depth of the table BEFORE the feature filter,
#       so removing a feature does not change the relative abundance of the ones
#       that stay.  Its shifts (relative -> absolute scale) are tuned jointly over
#       all datasets of the application, `correct = "tune"`.  The other methods
#       take no depth: each normalises within the table it is given.
#    4. Pan-disease and pan-tumor: the datasets of one context are pooled with a
#       fixed-effect meta-analysis.  Colorectal: the strata are the contexts.
#
#  Because the PALM shifts are tuned jointly, they depend on the set of features
#  PALM is given; deciding the features first makes that set the analysis set.
#
#  ANCOMBC2, MaAsLin3 and LinDA adjust for the same covariates as PALM in each
#  dataset (see `design_of()`).
#
#  Repeated samples from one participant (pan-disease, `cluster.rds`): PALM and
#  Melody are given the participant of every sample, and ANCOMBC2, MaAsLin3 and
#  LinDA fit a participant random intercept, (1 | subject).
#
#  Every method reports absolute-abundance associations: PALM through its tuned
#  shifts, ANCOMBC2 and LinDA through their own bias correction, and MaAsLin3
#  by subtracting the median coefficient of the dataset (subtract_median).
#
#  Usage, from the project root:
#      Rscript Analysis/3_summary_statistics.R <application> <method>
#      Rscript Analysis/3_summary_statistics.R CRC PALM
#      Rscript Analysis/3_summary_statistics.R HGMT ANCOMBC2
#
#    application  GMrepo | HGMT | CRC
#    method       PALM | ANCOMBC2 | MaAsLin3 | LinDA | Melody
#
#  One invocation = one (application, method) cell; the cells are independent and
#  can be run in any order or side by side.  Approximate run times: PALM 20 min
#  (pan-disease), 3 min (pan-tumor), 10 min (colorectal); ANCOMBC2 and MaAsLin3
#  fit a model per dataset and take about as long.
#
#  Output:  <app>/Data/Summary_stat_<method>.Rdata     context level (Melody: per
#                                                       dataset); names in OUT_FILE
#           <app>/Data/summary_stat.rds                 per dataset, PALM
#           <app>/Data/summary_stat_<method>.rds        per dataset, other methods
#           <app>/Data/MaAsLin3/<dataset>/              MaAsLin3's own output
#
#  The per-dataset .rds files are written only where datasets are pooled
#  (pan-disease and pan-tumor).  Make_TableS1.R reads the pan-disease PALM file
#  for the number of taxa each study can estimate, which the pooled object does
#  not carry.
#
#  Running a cell overwrites the summary file the model fits read.  The order of
#  the contexts in the PALM file is the order in which the leave-one-context-out
#  runs are numbered; 4_real_data_analysis.R puts the other methods' contexts in
#  that order.
# =============================================================================

  rm(list = ls())

  library(dplyr)
  library(stringr)

  ## ---- per-application settings ----------------------------------------------
  ## `context_of` maps a per-dataset key to the context the paper reports.  For
  ## colorectal the strata ARE the contexts, so there is no meta-analysis step;
  ## for the other two, PALM::palm.meta.summary() pools the datasets of one
  ## disease / tumour type into a single context-level summary.  `obj` is the
  ## name of the object in each output file.
  APPS <- list(
    GMrepo = list(
      data_dir  = "./GMrepo_analysis/Data",
      source    = "rds",                       # rel.abd.rds + covariate.* + cluster
      min_ctx   = 8,        # a species must pass in MORE than 8 diseases, i.e. >= 9
      prev_cut  = 0.1,      # prevalence a feature needs within a dataset
      correct   = "tune",
      meta      = TRUE,     # pool datasets within disease
      obj       = c(PALM = "summary_stat_meta_filter",
                    ANCOMBC2 = "summary_stat_meta_filter_ancombc2",
                    MaAsLin3 = "summary_stat_meta_filter_MaAsLin3",
                    LinDA    = "summary_stat_meta_filter_Linda",
                    Melody   = "summary_stat_melody")),
    HGMT = list(
      data_dir  = "./HGMT_analysis/Data",
      source    = "HGMT_analysis.Rdata",       # otu_filter, meta_filter, feature_ID
      min_ctx   = NA,       # feature set fixed by 0_preprocessing.R (feature_ID)
      prev_cut  = 0.1,
      correct   = "tune",
      meta      = TRUE,
      obj       = c(PALM = "summary_stat_meta_filter",
                    ANCOMBC2 = "summary_stat_meta_filter_ancombc2",
                    MaAsLin3 = "summary_stat_meta_filter_MaAsLin3",
                    LinDA    = "summary_stat_meta_filter_Linda",
                    Melody   = "summary_stat_melody")),
    CRC = list(
      data_dir  = "./CRC_analysis/Data",
      source    = "CRC_analysis.Rdata",        # otu_filter, meta_filter, depth
      min_ctx   = NA,       # feature set fixed by 0_preprocessing.R (273 species)
      prev_cut  = 0.1,
      correct   = "tune",
      meta      = FALSE,    # strata are the contexts
      obj       = c(PALM = "summary_stat_filter",
                    ANCOMBC2 = "summary_stat_filter_ancombc2",
                    MaAsLin3 = "summary_stat_filter_MaAsLin3",
                    LinDA    = "summary_stat_filter_LinDA",
                    Melody   = "summary_stat_melody"))
  )

  OUT_FILE <- c(PALM = "Summary_stat_SMESH.Rdata", ANCOMBC2 = "Summary_stat_ancombc2.Rdata",
                MaAsLin3 = "Summary_stat_MaAsLin3.Rdata", LinDA = "Summary_stat_LinDA.Rdata",
                Melody = "Summary_stat_Melody.Rdata")

  ## ---- inputs -----------------------------------------------------------------
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2)
    stop("need <application> <method>, e.g.\n",
         "  Rscript Analysis/3_summary_statistics.R CRC PALM")
  app <- args[1]; method <- args[2]

  ## Optional, for running a variant of an application without overwriting the
  ## outputs above: args[3] replaces the processed-data file (`source`, HGMT and
  ## CRC), and args[4] is appended to the name of every file and folder this
  ## script writes.
  ##   Rscript Analysis/3_summary_statistics.R HGMT PALM HGMT_analysis_alt.Rdata _alt
  src_override <- if (length(args) >= 3 && nzchar(args[3])) args[3] else NULL
  tag          <- if (length(args) >= 4 && nzchar(args[4])) args[4] else ""
  if (!app %in% names(APPS))
    stop("unknown application '", app, "'; choose ", paste(names(APPS), collapse = ", "))
  if (!method %in% names(OUT_FILE))
    stop("unknown method '", method, "'; choose ", paste(names(OUT_FILE), collapse = ", "))
  if (!dir.exists("utility"))
    stop("run this from the project root, e.g. Rscript Analysis/3_summary_statistics.R CRC PALM")

  cfg <- APPS[[app]]
  if (!is.null(src_override)) cfg$source <- src_override
  out_file <- file.path(cfg$data_dir, sub("[.]Rdata$", paste0(tag, ".Rdata"), OUT_FILE[[method]]))
  maaslin_out <- file.path(cfg$data_dir, paste0("MaAsLin3", tag))

  message(app, " | ", method, " -> ", out_file)


# =============================================================================
#  1. Load the processed data; decide the analysis features FIRST
# =============================================================================
#  The three applications are stored differently; this section brings all three
#  to the same objects:
#    otu_filter    per dataset count matrix, samples x analysis features
#    depth         per dataset sequencing depth, from BEFORE the feature filter
#    meta_filter   per dataset metadata, aligned to otu_filter
#    cov_adjust    covariates to adjust for (NULL where none)
#    clust         repeated-measure grouping (empty where none)
#    context_of    dataset key -> context label
#    feature_ID    the analysis features
#    row_ID        rows of the per-dataset matrices of ANCOMBC2, MaAsLin3, LinDA

  clust <- list()

  if (app == "CRC") {

    ## 0_preprocessing.R already reduced the strata to the analysis species and
    ## kept `depth`, the row sums before that filter.
    e <- new.env(); load(file.path(cfg$data_dir, cfg$source), envir = e)
    otu_filter  <- e$otu_filter
    meta_filter <- e$meta_filter
    depth       <- e$depth[names(otu_filter)]
    stopifnot(all(vapply(names(otu_filter), function(d)
      identical(names(depth[[d]]), rownames(otu_filter[[d]])), logical(1))))
    cov_adjust  <- NULL
    ## disease indicator: anything that is not a Control
    grp_of     <- function(d) as.numeric(d$Disease != "Control")
    context_of <- setNames(names(otu_filter), names(otu_filter))   # identity
    feature_ID <- unique(unlist(lapply(otu_filter, colnames)))
    row_ID     <- feature_ID

  } else if (app == "HGMT") {

    ## 0_preprocessing.R has already reduced the tables to the analysis genera
    ## (`feature_ID`).
    e <- new.env(); load(file.path(cfg$data_dir, cfg$source), envir = e)
    otu_filter <- e$otu_filter
    feature_ID <- e$feature_ID
    row_ID     <- feature_ID
    cov_adjust <- e$covariate.adjust_filter

    ## Depth over all genera, from the unfiltered tables of 0_preprocessing.R.
    raw <- new.env(); load(file.path(cfg$data_dir, "HGMT_16S.Rdata"), envir = raw)
    stopifnot(all(names(otu_filter) %in% names(raw$otu_final)))
    depth <- lapply(setNames(names(otu_filter), names(otu_filter)), function(d) {
      full <- rowSums(raw$otu_final[[d]])
      stopifnot(all(rownames(otu_filter[[d]]) %in% names(full)))
      full[rownames(otu_filter[[d]])]
    })

    ## meta_filter holds tibbles, which carry no rownames; index them by Run ID
    ## so they line up with otu_filter.
    meta_filter <- lapply(names(otu_filter), function(d) {
      m <- as.data.frame(e$meta_filter[[d]], stringsAsFactors = FALSE)
      rownames(m) <- as.character(m$`Run ID`)
      m[rownames(otu_filter[[d]]), , drop = FALSE]
    })
    names(meta_filter) <- names(otu_filter)

    ## context = tumour type, recovered by stripping the project prefix
    context_of <- setNames(
      str_remove(names(otu_filter), "^PRJ[A-Z0-9-]+(?:_(?:16S|WGS|PE|SE))?_"),
      names(otu_filter))

    grp_of <- function(d) as.numeric(d$`Phenotype name` != "Health")

  } else {   ## GMrepo

    rel.abd    <- readRDS(file.path(cfg$data_dir, "rel.abd.rds"))
    cov.int    <- readRDS(file.path(cfg$data_dir, "covariate.interest.rds"))
    cov_all    <- readRDS(file.path(cfg$data_dir, "covariate.adjust.rds"))
    cluster    <- readRDS(file.path(cfg$data_dir, "cluster.rds"))
    psum       <- openxlsx::read.xlsx(file.path(cfg$data_dir, "GMrepo_project_summary.xlsx"))

    ## context = disease name, looked up from the project-disease key
    mesh <- unique(psum[, c("disease_mesh", "disease_name")])
    context_of <- setNames(
      mesh$disease_name[match(sub("^.*_", "", names(rel.abd)), mesh$disease_mesh)],
      names(rel.abd))
    stopifnot(!anyNA(context_of))

    ## ---- the analysis species, from prevalence alone ------------------------
    ## project x species: is the prevalence above the cut in that project?
    species_all <- sort(unique(unlist(lapply(rel.abd, colnames))))
    passes <- sapply(rel.abd, function(Y) {
      p <- setNames(numeric(length(species_all)), species_all)
      p[colnames(Y)] <- colMeans(Y != 0)
      p > cfg$prev_cut
    })
    ## a disease can estimate a species when at least one of its projects can
    n_ctx <- rowSums(sapply(unique(context_of), function(ctx)
      rowSums(passes[, context_of == ctx, drop = FALSE]) > 0))
    feature_ID <- names(n_ctx)[n_ctx > cfg$min_ctx]
    message("  analysis species: ", length(feature_ID), " of the ", sum(rowSums(passes) > 0),
            " above ", 100 * cfg$prev_cut, "% prevalence in some project",
            "  (in more than ", cfg$min_ctx, " diseases)")

    ## Rows of the output matrices, a superset of the analysis species with NA
    ## outside them:
    ##   ANCOMBC2, MaAsLin3, LinDA  every species in the data
    ##   PALM                       every species above the prevalence cut in
    ##                              some project, in the order the projects list
    ##                              them
    row_ID    <- species_all
    palm_rows <- unique(unlist(lapply(rel.abd, function(Y)
      colnames(Y)[colMeans(Y != 0) > cfg$prev_cut])))

    ## ---- reduce the tables, keeping the depth over all species --------------
    otu_filter <- list(); depth <- list(); meta_filter <- list(); cov_adjust <- list()
    for (d in names(rel.abd)) {
      Y    <- rel.abd[[d]]
      full <- rowSums(Y)
      Y    <- Y[, intersect(colnames(Y), feature_ID), drop = FALSE]
      ## A sample with no read in any analysis species has no relative abundance
      ## to analyse, so it leaves, for every method.
      empty <- rowSums(Y) == 0
      if (any(empty))
        message("  ", d, ": ", sum(empty), " sample(s) with no reads in the analysis species removed (",
                paste(rownames(Y)[empty], collapse = ", "), ")")
      keep <- rownames(Y)[!empty]
      otu_filter[[d]]  <- Y[keep, , drop = FALSE]
      depth[[d]]       <- full[keep]
      meta_filter[[d]] <- data.frame(disease = as.integer(cov.int[[d]][keep, 1]),
                                     row.names = keep)
      if (!is.null(cov_all[[d]])) cov_adjust[[d]] <- cov_all[[d]][keep, , drop = FALSE]
      if (!is.null(cluster[[d]])) clust[[d]]      <- cluster[[d]][keep]
    }
    grp_of <- function(d) d$disease
  }

  ## Nor can a sample with no read in the analysis features its dataset can
  ## estimate (prevalence above 10% there and a count that varies, see
  ## `dataset_of()`); it is removed for every method.
  for (d in names(otu_filter)) {
    Y <- otu_filter[[d]]
    est <- colMeans(Y != 0) > cfg$prev_cut & apply(Y, 2, var) > 0
    empty <- rowSums(Y[, est, drop = FALSE]) == 0
    if (!any(empty)) next
    message("  ", d, ": ", sum(empty), " sample(s) with no reads in the features this dataset can estimate removed (",
            paste(rownames(Y)[empty], collapse = ", "), ")")
    otu_filter[[d]]  <- Y[!empty, , drop = FALSE]
    depth[[d]]       <- depth[[d]][!empty]
    meta_filter[[d]] <- meta_filter[[d]][!empty, , drop = FALSE]
    if (!is.null(cov_adjust[[d]])) cov_adjust[[d]] <- cov_adjust[[d]][!empty, , drop = FALSE]
    if (!is.null(clust[[d]]))      clust[[d]]      <- clust[[d]][!empty]
  }

  message("  contexts: ", length(unique(context_of)),
          " | datasets: ", length(otu_filter),
          " | analysis features: ", length(feature_ID))

  ## disease indicator of every dataset, one column, rows as the count table
  ci <- lapply(setNames(names(otu_filter), names(otu_filter)), function(d) {
    stopifnot(nrow(meta_filter[[d]]) == nrow(otu_filter[[d]]))
    matrix(grp_of(meta_filter[[d]]), ncol = 1,
           dimnames = list(rownames(otu_filter[[d]]), "disease"))
  })
  adj_arg   <- if (is.null(cov_adjust) || !length(cov_adjust)) NULL else cov_adjust
  clust_arg <- if (length(clust)) clust else NULL


# =============================================================================
#  2. Helpers
# =============================================================================

  ## An empty (est, stderr) pair on the output rows, so every dataset returns the
  ## same shape whatever it could fit.
  empty_sums <- function(n) {
    m <- matrix(NA_real_, length(row_ID), 1,
                dimnames = list(row_ID, "disease"))
    list(est = m, stderr = m, n = n)
  }

  ## The per-dataset matrix every method is given: the analysis features with
  ## prevalence above 10% and a count that varies in this dataset.
  dataset_of <- function(d) {
    Y <- otu_filter[[d]]
    keep <- intersect(feature_ID,
                      colnames(Y)[colMeans(Y != 0) > cfg$prev_cut & apply(Y, 2, var) > 0])
    Y[, keep, drop = FALSE]
  }

  ## Participant of each of `samples` in dataset `d`, or NULL where the samples
  ## of `d` are independent.
  subject_of <- function(d, samples) {
    if (is.null(clust_arg[[d]])) return(NULL)
    stopifnot(all(samples %in% names(clust_arg[[d]])))
    factor(clust_arg[[d]][samples])
  }

  ## Model terms of ANCOMBC2, MaAsLin3 and LinDA in dataset `d`: disease status plus
  ## the covariates PALM adjusts for in that dataset (none where it adjusts for
  ## none), on the same samples.  Character covariates become factors.
  design_of <- function(d) {
    m  <- meta_filter[[d]] %>% dplyr::transmute(disease = grp_of(.))
    cv <- if (is.null(cov_adjust)) NULL else cov_adjust[[d]]
    if (!is.null(cv) && ncol(cv) > 0) {
      cv <- as.data.frame(cv)[rownames(otu_filter[[d]]), , drop = FALSE]
      cv[] <- lapply(cv, function(x) if (is.character(x)) factor(x) else x)
      stopifnot(!any(c("disease", "subject") %in% names(cv)),
                identical(make.names(names(cv)), names(cv)))
      m <- cbind(m, cv)
    }
    m
  }
  terms_of <- function(m) paste(names(m), collapse = " + ")   # "disease + host_age + sex"

  ## One progress line per dataset.  A dataset whose fit fails contributes no
  ## estimate, and the error is shown.
  report <- function(d, fit) {
    message("    ", d, " (", which(names(otu_filter) == d), "/", length(otu_filter), ")",
            if (inherits(fit, "try-error"))
              paste0("  FAILED: ", conditionMessage(attr(fit, "condition"))) else "")
  }

  ## Pool the per-dataset summaries of one context with a fixed-effect PALM
  ## meta-analysis.  Applications whose datasets already are contexts skip this.
  meta_by_context <- function(sums) {
    if (!cfg$meta) return(sums)
    out <- list()
    for (ctx in unique(context_of)) {
      keep <- names(sums)[context_of[names(sums)] == ctx]
      res  <- PALM::palm.meta.summary(summary.stats = sums[keep])
      out[[ctx]] <- list(
        est    = matrix(res$disease$coef, ncol = 1,
                        dimnames = list(res$disease$feature, "disease")),
        stderr = matrix(res$disease$stderr, ncol = 1,
                        dimnames = list(res$disease$feature, "disease")),
        n      = sum(vapply(sums[keep], function(d) d$n, numeric(1))))
    }
    out
  }

  ## Sets every estimate outside the analysis features to NA.  The tables are
  ## reduced before the methods run, so this only guards the saved object.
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

  ## A context-level summary written on a given set of rows; a row the summary
  ## has no estimate for stays NA.
  on_rows <- function(s, rows) {
    est <- matrix(NA_real_, length(rows), 1, dimnames = list(rows, "disease"))
    se  <- est
    f   <- intersect(rownames(s$est), rows)
    est[f, 1] <- s$est[f, "disease"]
    se[f, 1]  <- s$stderr[f, "disease"]
    list(est = est, stderr = se, n = sum(as.numeric(s$n)))
  }

  ## Saves the per-dataset summaries before pooling, where datasets are pooled;
  ## for colorectal the strata are the contexts, so the context-level file
  ## already holds one summary per stratum.
  save_perstudy <- function(sums) {
    if (!isTRUE(cfg$meta)) return(invisible(NULL))
    f <- file.path(cfg$data_dir,
                   if (method == "PALM") sprintf("summary_stat%s.rds", tag)
                   else sprintf("summary_stat_%s%s.rds", method, tag))
    saveRDS(sums, f)
    message("  saved: ", f, "  (", length(sums), " datasets, before pooling)")
  }

  ## Saves `obj`, and the objects named in `extra`, to `out_file` under the
  ## object name of this application and method.
  save_as <- function(obj, extra = character(0)) {
    assign(cfg$obj[[method]], obj)
    save(list = c(cfg$obj[[method]], extra), file = out_file)
    message("  saved: ", out_file, "  (", length(obj), " contexts, object `",
            cfg$obj[[method]], "`)")
  }


# =============================================================================
#  3. The methods
# =============================================================================

if (method == "PALM") {

  ## PALM fits all datasets jointly: a null model on the per-dataset tables with
  ## the depth of the full tables, then one summary per dataset with the shifts
  ## tuned over all datasets together.
  null_obj <- PALM::palm.null.model(
    feature.counts   = lapply(setNames(names(otu_filter), names(otu_filter)), dataset_of),
    covariate.adjust = adj_arg,
    depth            = depth,
    prev.filter      = 0)

  ## palm.get.summary() switches the correction off for every dataset, with
  ## only a warning, when a feature's mean proportion in some dataset is 90% or
  ## more; stop instead.
  abd <- vapply(null_obj, function(x) isTRUE(x$abd), logical(1))
  if (any(abd)) stop("PALM would switch the correction off (dominant feature in: ",
                     paste(names(abd)[abd], collapse = ", "), ")")

  sums <- PALM::palm.get.summary(null.obj = null_obj, covariate.interest = ci,
                                 cluster = clust_arg, correct = cfg$correct)

  save_perstudy(sums)
  ctx_sums <- meta_by_context(sums)

  if (app == "GMrepo") {

    ## rows `palm_rows`, NA outside the analysis species
    ctx_sums <- lapply(ctx_sums, on_rows, rows = palm_rows)
    ## `dense_feature_ID`, saved with the summaries for Make_TableS1.R and
    ## Check_cluster_covariates.R: the species with an estimate in more than
    ## `min_ctx` diseases, which are the analysis species PALM was given.
    est_in <- rowSums(sapply(ctx_sums, function(s) !is.na(s$est[feature_ID, "disease"])))
    dense_feature_ID <- feature_ID[est_in > cfg$min_ctx]
    message("  species with an estimate in more than ", cfg$min_ctx, " diseases: ",
            length(dense_feature_ID), " of ", length(feature_ID))
    save_as(ctx_sums, extra = "dense_feature_ID")

  } else if (app == "CRC") {

    ## The strata by stage, adenoma -> early -> late, each stage in the order of
    ## the processed data.  This is the order the leave-one-context-out runs of
    ## SMESH-PALM are numbered in.
    stage    <- sub("^.*:", "", names(ctx_sums))
    ctx_sums <- ctx_sums[order(match(stage, c("Adenoma", "early", "late")))]
    save_as(lapply(ctx_sums, function(s) on_rows(s, rownames(s$est))))

  } else {

    save_as(ctx_sums)
  }


} else if (method == "Melody") {

  ## Melody has its own null model and no meta step here: the file keeps one
  ## summary per dataset, and melody.meta.summary() (6_comparison_models.R)
  ## pools them.
  null_obj <- miMeta::melody.null.model(
    feature.counts   = lapply(setNames(names(otu_filter), names(otu_filter)), dataset_of),
    covariate.adjust = adj_arg,
    prev.filter      = 0)

  sums <- miMeta::melody.get.summary(null.obj = null_obj, covariate.interest = ci,
                                     cluster = clust_arg)

  save_as(sums)


} else if (method == "ANCOMBC2") {

  source("./utility/ancombc.R")
  sums <- list()
  for (d in names(otu_filter)) {
    Y <- dataset_of(d)
    s <- empty_sums(nrow(Y))   # Y is samples x features
    m <- design_of(d)
    fixed <- terms_of(m)
    subj  <- subject_of(d, rownames(Y))
    if (!is.null(subj)) m$subject <- subj
    fit <- try(ancombc.fun(
      feature.table = t(Y),
      meta          = m,
      formula       = fixed,
      adjust.method = "fdr",
      group         = NULL,
      subject       = if (is.null(subj)) NULL else "subject",
      method        = "ancombc2"), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      ok <- fit$res$passed_ss_disease
      s$est[fit$res$taxon[ok], 1]    <- fit$res$lfc_disease[ok]
      s$stderr[fit$res$taxon[ok], 1] <- fit$res$se_disease[ok]
    }
    sums[[d]] <- s
    report(d, fit)
  }
  save_perstudy(sums)
  save_as(mask_to(meta_by_context(sums), feature_ID))


} else if (method == "MaAsLin3") {

  dir.create(maaslin_out, showWarnings = FALSE, recursive = TRUE)
  sums <- list()
  for (d in names(otu_filter)) {
    Y <- dataset_of(d)
    s <- empty_sums(nrow(Y))   # Y is samples x features
    m <- design_of(d)
    form <- paste("~", terms_of(m))
    subj <- subject_of(d, rownames(Y))
    if (!is.null(subj)) {
      m$subject <- subj
      form <- paste(form, "+ (1 | subject)")
    }
    fit <- try(maaslin3::maaslin3(
      input_data     = Y,
      input_metadata = m,
      output         = file.path(maaslin_out, d),
      formula        = form,
      normalization  = "TSS",
      transform      = "LOG",
      min_abundance  = 0,
      min_prevalence = 0,
      zero_threshold = 0,
      min_variance   = 0,
      augment        = TRUE,
      standardize    = FALSE,
      max_significance = 0.1,
      median_comparison_abundance  = TRUE,
      median_comparison_prevalence = FALSE,
      subtract_median = TRUE,
      max_pngs    = 100,
      save_models = FALSE), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      ## one row per feature and model term; keep the disease term only
      r <- fit$fit_data_abundance$results %>%
        dplyr::filter(metadata == "disease", !is.na(coef), !is.na(stderr))
      s$est[r$feature, 1]    <- r$coef
      s$stderr[r$feature, 1] <- r$stderr
    }
    sums[[d]] <- s
    report(d, fit)
  }
  save_perstudy(sums)
  save_as(mask_to(meta_by_context(sums), feature_ID))


} else {   ## LinDA

  sums <- list()
  for (d in names(otu_filter)) {
    Y <- t(dataset_of(d))
    Y <- Y[, colSums(Y) > 0, drop = FALSE]
    s <- empty_sums(ncol(Y))
    ## The design must have the samples kept above; otherwise linda() stops
    ## and the dataset gets no estimate.
    m <- design_of(d)[colnames(Y), , drop = FALSE]
    form <- paste("~", terms_of(m))
    subj <- subject_of(d, colnames(Y))
    if (!is.null(subj)) {
      m$subject <- subj
      form <- paste(form, "+ (1 | subject)")
    }
    fit <- try(MicrobiomeStat::linda(
      feature.dat      = Y,
      meta.dat         = m,
      formula          = form,
      feature.dat.type = "count",
      prev.filter      = 0,
      mean.abund.filter = 0,
      max.abund.filter = 0,
      adaptive         = TRUE,
      alpha            = 0.05), silent = TRUE)
    if (!inherits(fit, "try-error")) {
      o <- fit$output$disease
      s$est[rownames(o), 1]    <- o$log2FoldChange
      s$stderr[rownames(o), 1] <- o$lfcSE
    }
    sums[[d]] <- s
    report(d, fit)
  }
  save_perstudy(sums)
  save_as(mask_to(meta_by_context(sums), feature_ID))
}

  message("done.")
