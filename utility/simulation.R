# =============================================================================
#   simulation.R  --  shared parts of the two simulation scripts
# =============================================================================
#  simulate_data()   one replicate: N_STUDY semi-synthetic studies built from
#                    the colorectal template with MIDASim, with the true
#                    clusters and true signatures of the scenario
#  evaluable_sets()  the features each simulated study can estimate
#  evaluable_tables() each study's counts on those features, the table every
#                    method is given
#  interest_of()     the disease indicator on the samples of those tables
#  fe_effects()      cluster-level effects of a fixed-effect method, given a
#                    clustering of the studies
#  score_fit()       ARI and study-wise precision and recall of one method
#  smesh_score()     SMESH at one G or with G chosen by the smallest GIC, scored
#
#  1_simulation_stage1.R and 2_simulation_stage2.R call simulate_data() with
#  the same arguments, so a replicate has the same data in both.
# =============================================================================

  ## Prevalence a feature must exceed, in the template strata to be simulated
  ## and within a simulated study to be estimated.  Every method is given each
  ## study's features above it, with its own feature filters switched off.
  PREV_FILTER <- 0.1

  ## Minimum number of template strata in which a species must exceed
  ## PREV_FILTER to be simulated, the feature rule of the colorectal analysis.
  MIN_STRATA <- 23

  ## Number of template strata sampled in each replicate: 16 split exactly 2:1:1
  ## into three clusters (8, 4, 4) and 1:1 into two (8, 8).
  N_STUDY <- 16

  ## Candidate numbers of clusters of the stage-2 SMESH fits, among which the
  ## fit with the smallest GIC is reported.  The true G is at most 3.
  G_GRID <- 1:5

  ## Random starts of every SMESH fit.
  NSTART <- 5

  ## Information criterion (smesh.summary()'s support.ic) of every SMESH fit and
  ## fixed-effect meta-analysis: it selects the features within each G and gives
  ## the GIC compared across G, as in the real-data analyses.
  SUPPORT_IC <- "EBIC"

  #' One replicate of the simulation.
  #'
  #' @param s         replicate number; the data are generated with seed s + 2026
  #' @param Ka.per    proportion of the features that are true signatures
  #' @param pos.pt    probability that a signature has a positive effect
  #' @param scenario  1 to 5
  #' @param otu_data_sp  the template, one count table (samples x species) per
  #'                     colorectal stratum
  #' @return list with `rel.abd` (simulated counts, samples x features) and
  #'   `covariate.interest` (disease indicator), per study, `cluster` (true
  #'   cluster of every study) and `active` (features x clusters, TRUE where a
  #'   feature has a nonzero effect in a cluster).
  simulate_data <- function(s, Ka.per, pos.pt, scenario, otu_data_sp) {

    set.seed(s + 2026)

    ## fold-increase ranges: all-cluster shared, subset-shared, cluster-specific
    delta.gb <- c(2, 2.5)
    delta.12 <- c(3, 4)
    delta.sp <- c(5, 7)

    ## share of the signatures in each sharing pattern
    if (scenario == 2) {
      global.hom <- 1/2; G1.prop <- G2.prop <- 1/4
    } else if (scenario == 3) {
      global.hom <- 1/2; G12.prop <- G1.prop <- G2.prop <- G3.prop <- 1/8
    } else if (scenario == 4) {
      global.hom <- 1/4; G1.prop <- G2.prop <- 3/8
    } else if (scenario == 5) {
      global.hom <- 1/4; G12.prop <- G1.prop <- G2.prop <- G3.prop <- 3/16
    }

    ## Template species: prevalence above PREV_FILTER in at least MIN_STRATA
    ## strata, the species of the colorectal analysis.
    feature_ID <- names(which(table(unlist(lapply(otu_data_sp, function(d) {
      colnames(d)[colMeans(d != 0) > PREV_FILTER]
    }))) >= MIN_STRATA))

    ## N_STUDY of the template strata, in random order; the clusters are filled
    ## in that order, so the allocation of studies to clusters is random.
    rd_study <- sample(length(otu_data_sp), size = N_STUDY)
    otu_data_filter <- lapply(otu_data_sp[rd_study], function(d) {
      d <- d[, intersect(colnames(d), feature_ID)]
      d <- d[rowSums(d) > 0, ]
      d[, colSums(d) > 0]
    })
    re.lst <- names(otu_data_filter)
    L <- length(re.lst)
    uni.features <- unique(unlist(lapply(otu_data_filter, colnames)))

    ## A signature is positive (higher mean proportion in group 1) with
    ## probability pos.pt, negative (higher in group 0) otherwise.
    draw <- function(ids, range) {
      list(id = ids,
           pos = runif(length(ids)) < pos.pt,
           size = setNames(runif(length(ids), min = range[1], max = range[2]), ids))
    }

    if (scenario == 1) {
      sig <- list(hom = draw(sample(uni.features, length(uni.features) * Ka.per), delta.gb))
      G.lst <- setNames(rep(1, L), re.lst)
      patterns <- list(hom = 1)
    } else {
      hom.id <- sample(uni.features, length(uni.features) * Ka.per * global.hom)
      G1.id  <- sample(setdiff(uni.features, hom.id), length(uni.features) * Ka.per * G1.prop)
      G2.id  <- sample(setdiff(uni.features, c(hom.id, G1.id)), length(uni.features) * Ka.per * G2.prop)
      sig <- list(hom = draw(hom.id, delta.gb),
                  G1  = draw(G1.id,  delta.sp),
                  G2  = draw(G2.id,  delta.sp))
      if (scenario %in% c(3, 5)) {
        G3.id  <- sample(setdiff(uni.features, c(hom.id, G1.id, G2.id)),
                         length(uni.features) * Ka.per * G3.prop)
        G12.id <- sample(setdiff(uni.features, c(hom.id, G1.id, G2.id, G3.id)),
                         length(uni.features) * Ka.per * G12.prop)
        sig$G12 <- draw(G12.id, delta.12)
        sig$G3  <- draw(G3.id,  delta.sp)
        G.lst <- setNames(c(rep(1, round(L/2)), rep(2, round(L/4)),
                            rep(3, L - round(L/2) - round(L/4))), re.lst)
        patterns <- list(hom = 1:3, G12 = 1:2, G1 = 1, G2 = 2, G3 = 3)
      } else {
        G.lst <- setNames(c(rep(1, round(L/2)), rep(2, L - round(L/2))), re.lst)
        patterns <- list(hom = 1:2, G1 = 1, G2 = 2)
      }
    }
    G <- max(G.lst)

    ## truth: features x clusters
    active <- matrix(FALSE, length(uni.features), G,
                     dimnames = list(uni.features, as.character(seq_len(G))))
    for (p in names(sig)) active[sig[[p]]$id, patterns[[p]]] <- TRUE

    rel.abd <- list()
    covariate.interest <- list()
    for (d in re.lst) {
      Y <- otu_data_filter[[d]]
      n <- nrow(Y)

      ## fold increase of the mean proportions in group 1 (beta.pos) and in
      ## group 0 (beta.neg) for the signatures active in this study's cluster
      beta.pos <- beta.neg <- setNames(rep(1, length(uni.features)), uni.features)
      for (p in names(sig)) {
        if (!G.lst[d] %in% patterns[[p]]) next
        x <- sig[[p]]
        beta.pos[x$id[x$pos]]  <- x$size[x$pos]
        beta.neg[x$id[!x$pos]] <- x$size[!x$pos]
      }

      setup <- MIDASim::MIDASim.setup(Y, mode = "nonparametric", n.break.ties = 100)

      ## one group of floor(n/2) samples, with the mean proportions scaled by
      ## `beta` and renormalized
      one_group <- function(beta) {
        lib.size <- sample(rowSums(Y), size = floor(n/2), replace = TRUE)
        mean.avg.prop <- colMeans(Y / rowSums(Y))
        mean.avg.prop <- mean.avg.prop * beta[names(mean.avg.prop)]
        mean.avg.prop <- mean.avg.prop / sum(mean.avg.prop)

        obs.sample.1.ct <- rowSums(Y > 0)
        xvar <- log10(rowSums(Y))
        scamfit.non0 <- scam::scam(log10(obs.sample.1.ct) ~ s(xvar, bs = "mpi"))
        sample.1.ct <- 10^(predict(scamfit.non0, newdata = data.frame(xvar = log10(lib.size))))
        input.sample.prop <- sample.1.ct / ncol(Y)
        input.taxa.prop <- setup$taxa.1.prop * (sum(input.sample.prop) * ncol(Y) / floor(n/2)) /
          sum(setup$taxa.1.prop)

        modified <- MIDASim::MIDASim.modify(setup,
                                            lib.size = lib.size,
                                            mean.rel.abund = mean.avg.prop,
                                            sample.1.prop = input.sample.prop,
                                            taxa.1.prop = input.taxa.prop)
        MIDASim::MIDASim(modified)$sim_count
      }

      Yd <- rbind(one_group(beta.neg), one_group(beta.pos))
      rownames(Yd) <- paste0("CS_", d, "_", seq_len(2 * floor(n/2)))
      rel.abd[[d]] <- Yd
      covariate.interest[[d]] <- matrix(rep(c(0, 1), each = floor(n/2)), ncol = 1,
                                        dimnames = list(rownames(Yd), "disease"))
    }

    list(rel.abd = rel.abd, covariate.interest = covariate.interest,
         cluster = G.lst, active = active)
  }

  #' Features each study can estimate: prevalence above PREV_FILTER and a
  #' count that varies across samples.  The same sets are used for every method.
  evaluable_sets <- function(rel.abd) {
    lapply(rel.abd, function(Y) {
      colnames(Y)[colMeans(Y != 0) > PREV_FILTER & apply(Y, 2, var) > 0]
    })
  }

  #' Each study's counts (samples x features) on its evaluable features.  A
  #' sample with no read in them is left out, for every method.
  evaluable_tables <- function(rel.abd, evaluable) {
    setNames(lapply(names(rel.abd), function(d) {
      Y <- rel.abd[[d]][, evaluable[[d]], drop = FALSE]
      Y[rowSums(Y) > 0, , drop = FALSE]
    }), names(rel.abd))
  }

  #' The disease indicator of each study on the samples of `tables`.
  interest_of <- function(covariate.interest, tables) {
    setNames(lapply(names(tables), function(d)
      covariate.interest[[d]][rownames(tables[[d]]), , drop = FALSE]), names(tables))
  }

  #' Cluster-level effects of a fixed-effect method: fe_fit() within each
  #' cluster of `cl` (named by study).  Features x clusters, NA where no study of
  #' the cluster estimates the feature, 0 where the cluster does not select it.
  fe_effects <- function(summary.stats, cl) {
    groups <- sort(unique(cl))
    cols <- lapply(groups, function(g) fe_fit(summary.stats[names(cl)[cl == g]],
                                              support.ic = SUPPORT_IC))
    feats <- sort(Reduce(union, lapply(cols, names)))
    E <- matrix(NA_real_, length(feats), length(groups),
                dimnames = list(feats, as.character(groups)))
    for (j in seq_along(groups)) E[names(cols[[j]]), j] <- cols[[j]]
    E
  }

  #' ARI and signature detection of one method.
  #'
  #' @param E       features x clusters effects: NA where the cluster cannot
  #'                estimate the feature, 0 where it does not select it
  #' @param assign  cluster of every study, a column name of E, named by study
  #' @param sim     the output of simulate_data()
  #' @param evaluable  evaluable_sets() of the replicate
  #' @return one-row data frame.  Study-wise precision and recall, restricted
  #'   to the features the study can estimate, are averaged over the studies
  #'   where they are defined: precision over studies with at least one
  #'   selected feature, recall over studies with at least one true signature;
  #'   n_* give the numbers of studies averaged.  A feature is all-cluster
  #'   shared when it is selected in every cluster that can estimate it, and at
  #'   least two clusters can (one when there is a single cluster), the rule of
  #'   miMeta::signature_table(); otherwise a selected feature is context-
  #'   dependent.  The truth is defined from the true clusters: a signature is
  #'   all-cluster shared when it is active in every true cluster and
  #'   context-dependent when it is active in some but not all.
  score_fit <- function(E, assign, sim, evaluable) {

    stopifnot(setequal(names(assign), names(sim$cluster)))
    assign <- as.character(assign[names(sim$cluster)])

    sel <- !is.na(E) & E != 0
    n.est <- rowSums(!is.na(E))
    shared_hat <- rownames(E)[rowSums(sel) > 0 & rowSums(sel) == n.est &
                                n.est >= min(2, ncol(E))]
    dep_hat <- setdiff(rownames(E)[rowSums(sel) > 0], shared_hat)

    A <- sim$active
    shared_true <- rownames(A)[rowSums(A) == ncol(A)]
    dep_true    <- rownames(A)[rowSums(A) > 0 & rowSums(A) < ncol(A)]

    prec_rec <- function(keep_hat, keep_true) {
      pr <- t(vapply(seq_along(assign), function(i) {
        d  <- names(sim$cluster)[i]
        ev <- evaluable[[d]]
        S  <- intersect(intersect(ev, rownames(E)[sel[, assign[i]]]), keep_hat)
        Tr <- intersect(intersect(ev, rownames(A)[A[, sim$cluster[[d]]]]), keep_true)
        tp <- length(intersect(S, Tr))
        c(prec = if (length(S))  tp / length(S)  else NA,
          rec  = if (length(Tr)) tp / length(Tr) else NA,
          f1   = if (length(S) + length(Tr)) 2 * tp / (length(S) + length(Tr)) else NA)
      }, numeric(3)))
      c(mean(pr[, "prec"], na.rm = TRUE), mean(pr[, "rec"], na.rm = TRUE),
        mean(pr[, "f1"], na.rm = TRUE), colSums(!is.na(pr)))
    }

    all_sel <- rownames(E)
    all_true <- rownames(A)
    o <- prec_rec(all_sel, all_true)
    h <- prec_rec(shared_hat, shared_true)
    c_ <- prec_rec(dep_hat, dep_true)
    nan2na <- function(x) ifelse(is.nan(x), NA, x)

    data.frame(
      G_hat = length(unique(assign)),
      ARI   = mclust::adjustedRandIndex(assign, sim$cluster),
      Precision = nan2na(o[1]), Recall = nan2na(o[2]), F1 = nan2na(o[3]),
      Precision_hom = nan2na(h[1]), Recall_hom = nan2na(h[2]), F1_hom = nan2na(h[3]),
      Precision_het = nan2na(c_[1]), Recall_het = nan2na(c_[2]), F1_het = nan2na(c_[3]),
      n_prec = o[4], n_rec = o[5],
      n_prec_hom = h[4], n_rec_hom = h[5],
      n_prec_het = c_[4], n_rec_het = c_[5],
      row.names = NULL)
  }

  #' SMESH on one set of summary statistics, scored.  `G` is one number, the fit
  #' at that G, or a vector of candidates, for which smesh.summary() fits every
  #' candidate and returns the fit with the smallest GIC.  Returns one row of
  #' scores (`result`) and the fit (`fit`): effects, assignment, GIC and, for
  #' several candidates, the GIC of each.  A failed fit gives a row of NA.
  smesh_score <- function(summary.stats, sim, evaluable, label, G) {
    f <- tryCatch(miMeta::smesh.summary(summary.stats = summary.stats, G = G,
                                        nstart = NSTART, support.ic = SUPPORT_IC)$disease,
                  error = function(e) {
                    message("SMESH at G = ", paste(G, collapse = ", "), ": ", conditionMessage(e))
                    NULL
                  })
    if (is.null(f)) {
      sc <- score_fit(matrix(0, 1, 1, dimnames = list("none", "1")),
                      setNames(rep("1", length(sim$cluster)), names(sim$cluster)),
                      sim, evaluable)
      sc[] <- NA
      return(list(result = cbind(method = label, G = NA_real_, gic = NA_real_, sc),
                  fit = NULL))
    }
    a <- setNames(f$context_assignments$cluster, f$context_assignments$context)
    list(result = cbind(method = label, G = ncol(f$effects), gic = f$gic,
                        score_fit(f$effects, a, sim, evaluable)),
         fit = list(effects = f$effects, assign = a, gic = f$gic,
                    gic_path = f$diagnostics$gic_path))
  }
