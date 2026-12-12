# =============================================================================
#   Figure S4 - pan-tumor application, sensitivity analyses
#
#  Run from the project root: Rscript Rscript/FigureS4.R
# =============================================================================
#  Panel A  cluster-level effects, SMESH-PALM stacked against every competitor,
#           all at the G that SMESH-PALM selects on all data
#  Panel B  number of clusters selected, all data vs leave-one-context-out
#  Panel C  retention, stability and ARI of the four SMESH fits under
#           leave-one-context-out, every fit read at the number of clusters it
#           selects itself
#
#  G is the candidate with the smallest GIC (EBIC), the smaller G on a tie.
#  Clusters are drawn in the order of the main figure (Rscript/Figure5.R), the
#  most parsimonious first.
#
#  Writes HGMT_analysis/Figure/SFig6_A.png, SFig6_B.png and SFig6_C.png.
# =============================================================================

  rm(list = ls())

  library(dplyr)
  library(tibble)
  library(ggplot2)

  source("./utility/heatmap_util.R")

  ## ---- configuration ---------------------------------------------------------
  loso_dir  <- "./HGMT_analysis/HGMT_loso"
  model_dir <- "./HGMT_analysis/Model"
  data_dir  <- "./HGMT_analysis/Data"
  fig_dir   <- "./HGMT_analysis/Figure"

  ## Panels B and C take their runs from the contexts in the summary statistics
  ## (s1 to s11, one held out each, and s100 for all data).
  G_grid    <- 1:6       # candidate cluster counts

  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

  ## Object name of each method's model in the files that
  ## Analysis/4_real_data_analysis.R saves.
  model_object <- c(
    SMESH    = "SMESH_model",
    ANCOMBC2 = "ANCOMBC2_model",
    LinDA    = "LinDA_model",
    MaAsLin3 = "MaAsLin2_model"
  )

  ## Label used in the figures -> method name in the file names.
  gic_methods <- c(
    "SMESH-PALM"     = "SMESH",
    "SMESH-ANCOMBC2" = "ANCOMBC2",
    "SMESH-LinDA"    = "LinDA",
    "SMESH-MaAsLin3" = "MaAsLin3"
  )

  #' Load one fit: `Model<G>_<method>_s<s>.Rdata`.
  load_fit <- function(method, G, s) {
    f <- file.path(loso_dir, paste0("Model", G, "_", method, "_s", s, ".Rdata"))
    e <- new.env()
    load(f, envir = e)
    get(model_object[[method]], envir = e)
  }

  #' Cluster of each study for SKM or SHC, from the `tab` (cluster / study) that
  #' Analysis/4_real_data_analysis.R saves.
  load_tab <- function(method, G, s) {
    f <- file.path(loso_dir, paste0("Model", G, "_", method, "_s", s, ".Rdata"))
    e <- new.env()
    load(f, envir = e)
    setNames(e$tab$cluster, e$tab$study)
  }

  #' Hard cluster assignment, named by study.
  cluster_vec <- function(model) {
    setNames(apply(model$disease$W, 1, which.max), rownames(model$disease$W))
  }

  #' The G with the smallest GIC over the candidates (the smaller G on a tie).
  #' Every fit must be an EBIC fit (support.ic = "EBIC" in
  #' Analysis/4_real_data_analysis.R), whose GIC is the one compared across G.
  #'
  #' Panels A, B and C share this function, so the G a fit is read at and the
  #' G drawn for it cannot drift apart.
  select_G <- function(method, s, G_grid. = G_grid) {
    gic <- vapply(G_grid., function(g) {
      d <- load_fit(method, g, s)$disease
      if (!identical(d$support.ic, "EBIC"))
        stop(method, " at G = ", g, ", s = ", s, " is not an EBIC fit; refit it with ",
             "Analysis/4_real_data_analysis.R")
      d$gic
    }, numeric(1))
    G_grid.[which.min(gic)]
  }


  # =============================================================================
  #  Panel A - cluster-level effects, method by method
  # =============================================================================

  load(file.path(data_dir, "Summary_stat_SMESH.Rdata"))   # summary_stat_meta_filter

  ## Panel A compares the methods at one G, the one SMESH-PALM selects on all
  ## data.
  G <- select_G("SMESH", 100)
  message("Panel A: G = ", G, " (SMESH-PALM, all data)")

  SMESH_model    <- load_fit("SMESH",    G, 100)
  ANCOMBC2_model <- load_fit("ANCOMBC2", G, 100)
  LinDA_model    <- load_fit("LinDA",    G, 100)
  MaAsLin2_model <- load_fit("MaAsLin3", G, 100)

  SHC_tab <- load_tab("SHC", G, 100)
  SKM_tab <- load_tab("SKM", G, 100)

  load(file.path(model_dir, sprintf("SHC_FE_G%d.Rdata", G)));    SHC_detect <- detect.signal
  load(file.path(model_dir, sprintf("SKMean_FE_G%d.Rdata", G))); SKM_detect <- detect.signal
  load(file.path(model_dir, "Melody_model.Rdata"))  # Melody_mod

  W          <- round(SMESH_model$disease$W)
  feature.ID <- rownames(SMESH_model$disease$mu)
  ref_cluster <- cluster_vec(SMESH_model)

  stats <- summary_stat_matrices(summary_stat_meta_filter, feature.ID)
  beta  <- mask_unobserved_clusters(SMESH_model$disease$mu, W, stats$est)

  ## ---- display order (same rule as the main figure) --------------------------
  cluster_order <- order_clusters_by_selection(beta)
  estimable     <- estimable_clusters(W, stats$est)
  species_lst   <- build_signature_groups(beta, cluster_order, estimable = estimable)

  ## Which clusters can estimate a feature depends on the summary statistics a
  ## method was fitted on, so every method is paired with its own.  SKM+FE and
  ## SHC+FE are fitted on the PALM summaries.
  load_sums <- function(file, obj) {
    e <- new.env(); load(file.path(data_dir, file), envir = e); get(obj, envir = e)
  }
  est_of <- list(
    "SMESH-PALM"     = stats$est,
    "SMESH-ANCOMBC2" = summary_stat_matrices(
       load_sums("Summary_stat_ancombc2.Rdata", "summary_stat_meta_filter_ancombc2"), feature.ID)$est,
    "SMESH-LinDA"    = summary_stat_matrices(
       load_sums("Summary_stat_LinDA.Rdata", "summary_stat_meta_filter_Linda"), feature.ID)$est,
    "SMESH-MaAsLin3" = summary_stat_matrices(
      load_sums("Summary_stat_MaAsLin3.Rdata", "summary_stat_meta_filter_MaAsLin3"), feature.ID)$est,
    "SKM+FE"         = stats$est,
    "SHC+FE"         = stats$est
  )

  ## One row block per method: its effect matrix, its cluster assignment and its
  ## membership matrix.  The block's columns are put in the reference display
  ## order, so the blocks line up cluster for cluster with SMESH-PALM.
  meta_panels <- list(
    list(label = "SMESH-PALM",     AA = SMESH_model$disease$mu,    cl = ref_cluster,
         W = W),
    list(label = "SMESH-ANCOMBC2", AA = ANCOMBC2_model$disease$mu, cl = cluster_vec(ANCOMBC2_model),
         W = round(ANCOMBC2_model$disease$W)),
    list(label = "SMESH-LinDA",    AA = LinDA_model$disease$mu,    cl = cluster_vec(LinDA_model),
         W = round(LinDA_model$disease$W)),
    list(label = "SMESH-MaAsLin3", AA = MaAsLin2_model$disease$mu, cl = cluster_vec(MaAsLin2_model),
         W = round(MaAsLin2_model$disease$W)),
    list(label = "SKM+FE",         AA = SKM_detect,                cl = SKM_tab,
         W = tab_to_W(SKM_tab)),
    list(label = "SHC+FE",         AA = SHC_detect,                cl = SHC_tab,
         W = tab_to_W(SHC_tab))
  )

  g_A_lst <- lapply(meta_panels, function(p) {
    est  <- est_of[[p$label]][rownames(p$AA), rownames(p$W), drop = FALSE]
    Ecl  <- estimable_clusters(p$W, est)
    ## Mask first, as the main figure does, then send the unestimable cells to
    ## grey so they read differently from a cluster that selected nothing.
    AAm  <- mask_unobserved_clusters(p$AA, p$W, est)
    cols <- tag_cols_in_ref_order(ref_cluster, p$cl, cluster_order)
    plot.single.study.heatmap.meta(
      x            = rev(cols),          # y is drawn bottom-up
      species_lst  = species_lst,
      G            = G,
      cluster_cols = cluster_palette(G, prefix = "C"),
      AA           = AAm,
      mx           = 2,
      step         = 0.01,
      text         = FALSE,
      estimable    = Ecl
    )
  })

  ## Melody fits one pooled model, so it contributes a single row.
  melody_mat <- matrix(Melody_mod$disease$coef, ncol = 1,
                       dimnames = list(names(Melody_mod$disease$coef), "1"))

  g_A_lst <- c(g_A_lst, list(
    plot.single.study.heatmap.meta(
      x            = 1,
      species_lst  = species_lst,
      G            = G,
      cluster_cols = cluster_palette(G, prefix = "C"),
      AA           = melody_mat,
      mx           = 2,
      step         = 0.01,
      text         = FALSE
    )
  ))

  g_A <- ggpubr::ggarrange(plotlist = g_A_lst, ncol = 1)

  ggsave(
    filename = file.path(fig_dir, "SFig6_A.png"),
    plot = g_A,
    width = 700, height = 320, units = "mm", dpi = 300
  )


  # =============================================================================
  #  Number of clusters each fit selects
  # =============================================================================
  #  Panels B and C both rest on this table, so the G drawn for a fit in Panel B
  #  is the G it is read at in Panel C.

  study_id <- names(summary_stat_meta_filter)
  runs     <- c(seq_along(study_id), 100)   # leave-one-context-out runs, then all data

  ## G_sel[run, method]: the G with the smallest GIC of that fit.
  G_sel <- vapply(gic_methods, function(m) {
    vapply(runs, function(s) select_G(m, s), numeric(1))
  }, numeric(length(runs)))
  rownames(G_sel) <- c(study_id, "ALL")


  # =============================================================================
  #  Panel B - number of clusters selected
  # =============================================================================

  G_tab <- bind_rows(lapply(names(gic_methods), function(label) {
    tibble(
      Method = label,
      G      = unname(G_sel[, label]),
      type   = ifelse(runs == 100, "ALL", "LOCO")
    )
  }))

  ## SKM and SHC choose G by the gap statistic with the one-standard-error rule
  ## (Analysis/7_skm_shc_gap.R), on the same runs.
  load(file.path(model_dir, "SKM_SHC_gap.Rdata"))   # gap_G
  stopifnot(setequal(gap_G$s, runs), all(table(gap_G$method) == length(runs)))
  G_tab <- bind_rows(G_tab, tibble(
    Method = paste0(gap_G$method, "+FE"),
    G      = gap_G$G,
    type   = ifelse(gap_G$s == 100, "ALL", "LOCO")
  ))

  method_order_B <- c(names(gic_methods), "SKM+FE", "SHC+FE")

  ## `G_grid` gives the axis a tick at every candidate G, selected or not.
  g_B <- plot_G_box(df = G_tab, method_order = method_order_B, G_grid = G_grid)

  ggsave(
    filename = file.path(fig_dir, "SFig6_B.png"),
    plot = g_B,
    width = 110, height = 110, units = "mm", dpi = 300
  )


  # =============================================================================
  #  Panel C - leave-one-context-out retention, stability and ARI
  # =============================================================================
  #  Every fit is read at the number of clusters it selects itself: the all-data
  #  fit at its own G and each leave-one-context-out refit at its own G.  A refit
  #  is compared with the all-data fit of the same method on the contexts both
  #  contain; the two may have different numbers of clusters.

  res <- bind_rows(lapply(names(gic_methods), function(label) {
    m <- gic_methods[[label]]
    cluster_global <- cluster_vec(load_fit(m, G_sel["ALL", label], 100))

    ## One leave-one-context-out refit per held-out study.
    runs_lst <- lapply(seq_along(study_id), function(s) {
      cl_sub <- cluster_vec(load_fit(m, G_sel[s, label], s))
      cl_sub <- cl_sub[intersect(names(cl_sub), study_id)]
      list(
        retain = retain_membership(cl_sub, cluster_global[names(cl_sub)]),
        ari    = mclust::adjustedRandIndex(cl_sub, cluster_global[names(cl_sub)])
      )
    })
    names(runs_lst) <- study_id

    ## Stability of study d: how often it keeps its membership across the refits
    ## it took part in.
    stability <- vapply(study_id, function(d) {
      mean(vapply(runs_lst, function(r) {
        if (d %in% names(r$retain$keep_status)) {
          as.numeric(r$retain$keep_status[[d]])
        } else {
          NA_real_
        }
      }, numeric(1)), na.rm = TRUE)
    }, numeric(1))

    tibble(
      Method    = label,
      retain    = vapply(runs_lst, function(r) r$retain$retain_rate, numeric(1)),
      stability = stability,
      ari       = vapply(runs_lst, function(r) r$ari, numeric(1)),
      study     = study_id
    )
  }))

  res$Method <- factor(res$Method, levels = names(gic_methods))

  ## One box plot per metric.  `coord_cartesian` zooms rather than filtering, so
  ## nothing is dropped silently if a value falls outside the nominal range.
  metric_box <- function(y, y_lab, y_lim = c(0, 1)) {
    ggplot(res, aes(x = Method, y = .data[[y]])) +
      geom_boxplot(outlier.shape = 16) +
      coord_cartesian(ylim = y_lim) +
      theme_bw() +
      labs(x = NULL, y = y_lab) +
      theme(
        legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(size = 14),
        axis.text.y = element_text(size = 13),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
        plot.margin = margin(5.5, 10, 5.5, 10, unit = "mm"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
      )
  }

  g_C <- patchwork::wrap_plots(
    list(
      metric_box("retain",    "Retention"),
      metric_box("stability", "Stability"),
      ## ARI can be negative, so its axis extends below 0 when needed.
      metric_box("ari",       "ARI", y_lim = range(c(0, 1, res$ari)))
    ),
    nrow = 1
  ) & theme(plot.margin = margin(5.5, 20, 5.5, 5.5))

  ggsave(
    filename = file.path(fig_dir, "SFig6_C.png"),
    plot = g_C,
    width = 250, height = 100, units = "mm", dpi = 300
  )
