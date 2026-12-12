# =============================================================================
#   smesh_miMeta.R  --  SMESH through miMeta::smesh.summary()
# =============================================================================
#  smesh_fit() fits SMESH with miMeta and returns, per covariate of interest,
#  the fit in the layout the figure and table scripts read:
#
#      mu        features x G   cluster effects of the unpenalized refit of the
#                               selected support, 0 where the feature is not
#                               selected or no context of the cluster
#                               estimates it; columns "1", ..., "G"
#      W         contexts x G   hard 0/1 cluster assignment
#      Pi        G              mixing proportions
#      gic                      GIC of the reported fit
#      mu_refit  features x G   the same effects, NA where no context of the
#                               cluster estimates the feature
#      W_post    contexts x G   posterior cluster memberships
#      smesh                    the miMeta::smesh.summary() output as returned
#      support.ic               the information criterion of the fit
#
#  `nstart` is the number of random starts.  `support.ic` ("EBIC", "BIC",
#  "HBIC" or "KBIC") is the information criterion that selects the support at
#  each G and gives the GIC that compares the candidate G; EBIC is the default
#  here and in miMeta.  tol and NMAX are the miMeta defaults.
#
#  fe_fit() is the fixed-effect meta-analysis of the comparison methods (True-
#  cluster FE, SKM + FE, SHC + FE): the l0-penalized selection of SMESH with a
#  single cluster, with EBIC or BIC as the information criterion.
# =============================================================================

  ## Stop unless miMeta 2.1.0 or later is installed and its smesh.summary()
  ## reports diagnostics$n_clusterings_empty (the number of clusterings with an
  ## empty cluster).  That diagnostic identifies the smesh.summary() these
  ## analyses are written for.
  if (!requireNamespace("miMeta", quietly = TRUE) ||
      utils::packageVersion("miMeta") < "2.1.0" ||
      !grepl("n_clusterings_empty", paste(deparse(body(miMeta::smesh.summary)), collapse = "")))
    stop("SMESH needs the current miMeta 2.1.0; reinstall it: ",
         "devtools::install_github(\"ZjpWei/miMeta\")")

  smesh_fit <- function(summary.stats, G = NULL, nstart = 20, support.ic = "EBIC",
                        verbose = FALSE) {
    fit <- miMeta::smesh.summary(summary.stats = summary.stats, G = G,
                                 support.ic = support.ic,
                                 nstart = nstart, verbose = verbose)
    lapply(fit, function(f) {
      if (is.null(f)) return(NULL)
      G0  <- ncol(f$effects)
      lab <- as.character(seq_len(G0))

      mu_refit <- f$effects
      colnames(mu_refit) <- lab
      mu <- mu_refit
      mu[is.na(mu)] <- 0

      a <- f$context_assignments
      W <- matrix(0, nrow(a), G0, dimnames = list(a$context, NULL))
      W[cbind(seq_len(nrow(a)), match(a$cluster, colnames(f$effects)))] <- 1

      W_post <- f$posterior_membership
      colnames(W_post) <- lab

      list(mu = mu, W = W, Pi = unname(f$mixing_proportions), gic = f$gic,
           mu_refit = mu_refit, W_post = W_post, smesh = f, support.ic = support.ic)
    })
  }

  ## Fixed-effect meta-analysis of the contexts in `summary.stats`: SMESH with
  ## G = 1.  Returns the effect of every feature that at least one of the
  ## contexts estimates, 0 where it is not selected.  smesh.summary() needs two
  ## contexts; for a single context the same criterion is evaluated directly:
  ## the features enter in order of their weighted squared estimate, and the
  ## number kept, 0 to round(K / 2) of the K estimable features, minimizes
  ##   GIC(s) = (weighted residual sum of squares + s log N) / N            (BIC)
  ##   GIC(s) = (weighted residual sum of squares + s log N
  ##             + log choose(K, s)) / N                                    (EBIC)
  ## as miMeta does.
  fe_fit <- function(summary.stats, covariate = "disease", support.ic = "EBIC") {
    support.ic <- match.arg(support.ic, c("EBIC", "BIC"))
    if (length(summary.stats) >= 2) {
      e <- miMeta::smesh.summary(summary.stats = summary.stats, G = 1,
                                 support.ic = support.ic,
                                 nstart = 1)[[covariate]]$effects
      return(setNames(e[, 1], rownames(e)))
    }
    s  <- summary.stats[[1]]
    b  <- s$est[, covariate]
    se <- s$stderr[, covariate]
    ok <- !is.na(b) & !is.na(se)
    b  <- b[ok]
    w  <- 1 / se[ok]^2
    gain  <- sort(w * b^2, decreasing = TRUE)
    sizes <- 0:round(length(b) / 2)
    gic   <- (sum(w * b^2) - c(0, cumsum(gain))[sizes + 1] + sizes * log(s$n) +
              if (support.ic == "EBIC") lchoose(length(b), sizes) else 0) / s$n
    keep  <- names(gain)[seq_len(sizes[which.min(gic)])]
    out   <- setNames(numeric(length(b)), names(b))
    out[keep] <- b[keep]
    out[sort(names(out))]
  }
