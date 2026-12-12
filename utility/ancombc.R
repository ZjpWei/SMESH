library("ANCOMBC")

## ANCOM-BC2 on one dataset: `feature.table` is features x samples, `meta` the
## sample data with the variables of `formula`, and `subject`, if given, the
## column of `meta` that enters as a random intercept.  Returns the ancombc2()
## output.
ancombc.fun <- function(feature.table,
                        meta,
                        formula,
                        adjust.method,
                        group,
                        subject = NULL,
                        method = "ancombc2"){

  ## With a random intercept, ANCOM-BC2 tries its mixed model on the first
  ## feature before fitting and stops if that fit fails, so the features are
  ## given most prevalent first.
  feature.table <- feature.table[order(-rowMeans(feature.table != 0)), , drop = FALSE]

  if(method == "ancombc2"){
    assays <- S4Vectors::SimpleList(counts = as.matrix(feature.table))
  }else{
    stop("Please use 'ancombc2' for analysis.")
  }
  
  smd <- S4Vectors::DataFrame(meta)
  tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(assays = assays, colData = smd)
  if(!is.null(subject)){
    subject <- paste0("(1 | ", subject, " )")
  }

  ## ANCOM-BC2 stops when the coefficient of a feature has zero variance (its
  ## nonzero counts fit the model exactly) and names those features.  They are
  ## removed and the remaining features are fitted again, so they get no
  ## estimate in this dataset.
  repeat {
    model <- tryCatch(
      ancombc2(data = tse, assay_name = "counts", tax_level = NULL,
               fix_formula = formula, rand_formula = subject,
               p_adj_method = adjust.method, pseudo = 0,
               prv_cut = 0, lib_cut = 0, s0_perc = 0.05,
               group = group, struc_zero = FALSE, neg_lb = FALSE,
               alpha = 0.05, n_cl = 1, verbose = TRUE,
               global = FALSE, pairwise = FALSE,
               dunnet = FALSE, trend = FALSE,
               iter_control = list(tol = 1e-5, max_iter = 20,
                                   verbose = FALSE),
               em_control = list(tol = 1e-5, max_iter = 100)),
      error = function(e) e)
    if (!inherits(model, "error")) break
    zero <- zero_variance_taxa(conditionMessage(model))
    if (!length(zero) || !all(zero %in% rownames(feature.table))) stop(model)
    message("ANCOM-BC2: removed ", length(zero), " zero-variance features: ",
            paste(zero, collapse = ", "))
    feature.table <- feature.table[setdiff(rownames(feature.table), zero), , drop = FALSE]
    tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
      assays = S4Vectors::SimpleList(counts = as.matrix(feature.table)), colData = smd)
  }
  return(model)
}

## The features named by ANCOM-BC2's zero-variance error, none for any other error.
zero_variance_taxa <- function(msg) {
  head <- "Zero variances have been detected for the following taxa:"
  if (!grepl(head, msg, fixed = TRUE)) return(character(0))
  line <- strsplit(strsplit(msg, head, fixed = TRUE)[[1]][2], "\n", fixed = TRUE)[[1]]
  line <- line[nzchar(trimws(line))][1]
  trimws(strsplit(line, ",", fixed = TRUE)[[1]])
}