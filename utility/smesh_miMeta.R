# =============================================================================
#   smesh_miMeta.R  --  SMESH through miMeta::smesh.summary()
# =============================================================================
#  The real-data scripts fit SMESH with the released package (miMeta 2.1.0 as
#  revised in November 2026, or later; every fit records its solver, "v6", in
#  `diagnostics$solver$version`) and save the fit in the layout the figure and
#  table scripts read, which is the layout utility/SMESH.R produced.  Per
#  covariate of interest:
#
#      mu        features x G   final cluster effects (unpenalized refit),
#                               0 where no context of the cluster estimates
#                               the feature; columns "1", ..., "G"
#      W         contexts x G   hard 0/1 cluster assignment
#      Pi        G              mixing proportions
#      gic                      GIC of the reported fit
#      mu_refit  features x G   the same effects, NA where a cluster has no data
#      W_post    contexts x G   posterior cluster memberships
#      smesh                    the miMeta::smesh.summary() output, unchanged
#
#  `nstart` is the number of random starts (the `nperm` of the earlier
#  implementation).  tol, NMAX and support.ic are the miMeta defaults.
# =============================================================================

  ## The first copy of miMeta 2.1.0 (October 2026) carries an earlier solver
  ## under the same version number, so the solver record is checked, not only
  ## the version.
  if (!requireNamespace("miMeta", quietly = TRUE) ||
      utils::packageVersion("miMeta") < "2.1.0" ||
      !exists("SMESH_FUNCTIONS_VERSION", envir = asNamespace("miMeta"),
              inherits = FALSE))
    stop("SMESH needs the current miMeta (2.1.0 with solver v6 or later); ",
         "reinstall it: devtools::install_github(\"ZjpWei/miMeta\")")

  smesh_fit <- function(summary.stats, G = NULL, nstart = 20, verbose = FALSE) {
    fit <- miMeta::smesh.summary(summary.stats = summary.stats, G = G,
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
           mu_refit = mu_refit, W_post = W_post, smesh = f)
    })
  }
