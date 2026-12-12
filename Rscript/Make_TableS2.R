# =============================================================================
#   Make_TableS2.R  --  Supplementary Table S2 (pan-tumor studies)
# =============================================================================
#  One row per study-tumor case-control comparison used in the pan-tumor
#  analysis (24 rows over 24 projects, 11 tumor types).  Each project
#  contributes one row, so no control appears in two rows.
#
#  The count tables, metadata and adjustment covariates are read from
#  HGMT_analysis/Data/HGMT_16S.Rdata and restricted to the datasets, runs and
#  genera of HGMT_analysis.Rdata, the object the analysis is fitted on.
#
#  Every count is taken after filtering, on the data every method is given:
#  "No. cases" and "No. controls" count the runs the analysis uses (the runs of
#  HGMT_analysis.Rdata, less those with no read in the analysis genera their
#  study can estimate, as in Analysis/3_summary_statistics.R), and "No. taxa"
#  is the number of analysis genera with prevalence above 10% in that study,
#  i.e. the genera estimable there.
#
#  Columns follow the Table S2 layout of the paper:
#    Tumor type | Project ID | Adjusted variables
#               | No. cases | No. controls | No. taxa
#
#  Writes ./Figure/TableS2_pan_tumor.tex and ./Figure/TableS2_pan_tumor.csv.
# =============================================================================

  rm(list = ls())
  suppressMessages({ library(dplyr); library(stringr) })

  out_tex <- "./Figure/TableS2_pan_tumor.tex"
  out_csv <- "./Figure/TableS2_pan_tumor.csv"
  dir.create("./Figure", showWarnings = FALSE, recursive = TRUE)

  e <- new.env(); load("HGMT_analysis/Data/HGMT_16S.Rdata", envir = e)
  otu <- e$otu_final; mt <- e$meta_final; ca <- e$covariate.adjust

  ctx_of <- function(k) str_remove(k, "^PRJ[A-Z0-9-]+(?:_(?:16S|WGS|PE|SE))?_")

  ## Display labels, the same as `rename_map` in Rscript/Figure5.R.  Types
  ## absent from the map keep their pipeline name (Melanoma), as dplyr::recode
  ## leaves them in the figure.
  rename_map <- c(
    "Esophageal Squamous Cell Carcinoma" = "Esophageal ESCC",
    "Acute Lymphoblastic Leukemia"       = "Hematologic ALL",
    "Non-Small-Cell Lung Cancer"         = "Lung NSCLC",
    "Hepatocellular Carcinoma"           = "Liver HCC",
    "Colorectal Cancer"                  = "Colorectal cancer",
    "Breast Cancer"                      = "Breast cancer",
    "Brain Tumor"                        = "Brain tumor",
    "Thyroid Cancer"                     = "Thyroid cancer",
    "Endometrial Cancer"                 = "Endometrial cancer",
    "Gastric Cancer"                     = "Gastric cancer")

  ## PRJNA626591 contributes one comparison, "Brain Tumor" (glioma and
  ## meningioma against the project's control group, displayed as "Brain
  ## tumor"); see `shared_control_rule` in Analysis/0_preprocessing.R.
  fix_label <- function(x) dplyr::recode(x, !!!rename_map)

  ## The feature set and the datasets are read from the object the analysis is
  ## fitted on rather than recomputed here, so the table follows the fit.
  ANALYSIS_FILE <- "HGMT_analysis/Data/HGMT_analysis.Rdata"

  a <- new.env(); load(ANALYSIS_FILE, envir = a)
  feature_ID <- a$feature_ID
  keep_ds    <- names(a$otu_filter)
  dropped    <- setdiff(names(otu), keep_ds)
  if (length(dropped))
    message("excluded from the table (not in ", basename(ANALYSIS_FILE), "): ",
            paste(sort(unique(ctx_of(dropped))), collapse = ", "),
            "  [", length(dropped), " datasets]")
  otu <- otu[keep_ds]; mt <- mt[keep_ds]; ca <- ca[intersect(names(ca), keep_ds)]

  ## Keep only the runs of meta_filter.  meta_final also holds the runs that the
  ## sample filter of Analysis/0_preprocessing.R removes (no read in any
  ## analysis genus).
  for (k in keep_ds) {
    in_fit <- as.character(mt[[k]]$`Run ID`) %in% as.character(a$meta_filter[[k]]$`Run ID`)
    stopifnot(nrow(otu[[k]]) == nrow(mt[[k]]),
              sum(in_fit) == nrow(a$meta_filter[[k]]))
    mt[[k]]  <- mt[[k]][in_fit, , drop = FALSE]
    otu[[k]] <- otu[[k]][in_fit, , drop = FALSE]
  }

  ## Analysis/3_summary_statistics.R then removes a run with no read in the
  ## analysis genera its study can estimate (prevalence above 10% there and a
  ## count that varies), for every method; the counts below are taken after it.
  estimable <- function(Y) colnames(Y)[colMeans(Y != 0) > 0.1 & apply(Y, 2, var) > 0]
  analysis_genera <- function(k) otu[[k]][, intersect(colnames(otu[[k]]), feature_ID), drop = FALSE]
  for (k in keep_ds) {
    Y <- analysis_genera(k)
    empty <- rowSums(Y[, estimable(Y), drop = FALSE]) == 0
    mt[[k]]  <- mt[[k]][!empty, , drop = FALSE]
    otu[[k]] <- otu[[k]][!empty, , drop = FALSE]
  }

  pretty_cov <- c(age = "Age", sex = "Sex", BMI = "BMI", country = "Country")

  tab <- bind_rows(lapply(names(otu), function(k) {
    md <- mt[[k]]
    adj <- ca[[k]]
    adj_vars <- if (is.null(adj) || ncol(adj) == 0) "--" else
      paste(sort(unname(pretty_cov[colnames(adj)])), collapse = ", ")
    tibble(
      `Tumor type`         = unname(fix_label(ctx_of(k))),
      `Project ID`         = gsub("-", ", ", as.character(md$`Project ID`[1])),
      `Adjusted variables` = adj_vars,
      `No. cases`          = sum(md$`Phenotype name` != "Health"),
      `No. controls`       = sum(md$`Phenotype name` == "Health"),
      `No. taxa`           = length(estimable(analysis_genera(k)))
    )
  })) %>% arrange(`Tumor type`, `Project ID`)

  print(as.data.frame(tab), row.names = FALSE)

  ids <- unlist(lapply(mt, function(z) as.character(z$`Run ID`)))
  cat("\nrows:", nrow(tab),
      "| projects:", length(unique(tab$`Project ID`)),
      "| tumour types:", length(unique(tab$`Tumor type`)),
      "| distinct samples:", length(unique(ids)),
      "| column sum:", sum(tab$`No. cases`) + sum(tab$`No. controls`),
      "| analysis genera:", length(feature_ID), "\n")

  write.csv(tab, out_csv, row.names = FALSE)

  esc  <- function(x) gsub("_", "\\\\_", as.character(x))
  body <- apply(tab, 1, function(r) paste0(paste(esc(r), collapse = " & "), " \\\\"))

  ## Caption sentence on control sharing, computed from the table rather than
  ## typed in.  `shared_control_rule` in Analysis/0_preprocessing.R makes every
  ## project contribute one comparison, so no control should sit in two rows;
  ## the sentence says so only when the counts confirm it.
  n_total    <- sum(tab$`No. cases`) + sum(tab$`No. controls`)
  n_distinct <- length(unique(ids))
  n_multi    <- sum(table(tab$`Project ID`) > 1)
  share_txt  <- if (n_multi == 0 && n_total == n_distinct) {
    "Each project contributes one comparison, so no sample appears in more than one row. "
  } else if (n_total == n_distinct) {
    paste0(n_multi, " projects contribute more than one comparison without sharing samples ",
           "between them. ")
  } else {
    paste0(n_multi, " projects contribute to more than one tumor type and share control ",
           "samples between comparisons, so the column totals (", n_total,
           ") exceed the number of distinct samples (", n_distinct, "). ")
  }

  tex <- c(
    "\\begin{table}[H]",
    "\\centering",
    "\\caption*{\\textbf{Table S2}: List of studies for the pan-tumor application.}",
    "\\resizebox{\\textwidth}{!}{",
    "\\begin{tabular}{lllrrr}",
    "\\toprule",
    "Tumor type & Project ID & Adjusted variables & No. cases & No. controls & No. taxa \\\\",
    "\\midrule",
    body,
    "\\bottomrule",
    "\\end{tabular}",
    "}",
    paste0("\\caption*{\\footnotesize The analysis comprises ", nrow(tab),
           " case--control comparisons from ", length(unique(tab$`Project ID`)),
           " projects across ", length(unique(tab$`Tumor type`)), " tumor types and ",
           format(n_distinct, big.mark = ","), " samples, counted after sample- and ",
           "feature-level filtering. ",
           share_txt,
           "Adjusted variables were selected per study by a within-study imbalance test; ",
           "``--'' denotes no adjustment. No. taxa is the number of the ", length(feature_ID),
           " analysis genera with prevalence above 10\\% in that study.}"),
    "\\end{table}")

  writeLines(tex, out_tex)
  cat("\nwritten:", out_tex, "and", out_csv, "\n")
