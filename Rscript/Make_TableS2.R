# =============================================================================
#   Make_TableS2.R  --  regenerate Supplementary Table S2 (pan-tumor studies)
# =============================================================================
#  One row per study-tumor case-control comparison actually used in the
#  pan-tumor analysis (25 rows over 25 projects, 11 tumor types).  Each project
#  contributes one row, so no control appears in two rows.
#
#  Read directly from HGMT_analysis/Data/HGMT_16S.Rdata, the object the
#  analysis was run on.  HGMT_info.xlsx is NOT used: it still lists 19 tumor
#  types (including four no longer modelled) and its N.taxa column matches
#  neither the raw nor the filtered genus count of any current study.
#
#  "No. taxa" is the number of genera in the analysis feature set reaching 10%
#  prevalence in that study, i.e. the genera estimable there.
#
#  NOTE the assay column reports HGMT's per-sample `Assay type`, which is WGS
#  for PRJEB38625 and PRJEB6070 even though those batches are named *_16S.
# =============================================================================

  rm(list = ls())
  suppressMessages({ library(dplyr); library(stringr) })

  out_tex <- "./Figure/TableS2_pan_tumor.tex"
  out_csv <- "./Figure/TableS2_pan_tumor.csv"
  dir.create("./Figure", showWarnings = FALSE, recursive = TRUE)

  e <- new.env(); load("HGMT_analysis/Data/HGMT_16S.Rdata", envir = e)
  otu <- e$otu_final; mt <- e$meta_final; ca <- e$covariate.adjust

  ctx_of <- function(k) str_remove(k, "^PRJ[A-Z0-9-]+(?:_(?:16S|WGS|PE|SE))?_")

  ## Display labels, identical to the ones drawn in the figures.
  ## SOURCE OF TRUTH: HGMT_analysis/Figure_HGMT.R (`rename_map`).
  ## Types absent from the map keep their pipeline name (Melanoma), exactly as
  ## dplyr::recode leaves them in the figure.
  rename_map <- c(
    "Esophageal Squamous Cell Carcinoma" = "Esophageal ESCC",
    "Acute Lymphoblastic Leukemia"       = "Hematologic ALL",
    "Non-Small-Cell Lung Cancer"         = "Lung NSCLC",
    "Hepatocellular Carcinoma"           = "Liver HCC",
    "Pancreatic Ductal Adenocarcinoma"   = "Pancreatic PDAC",
    "Colorectal Cancer"                  = "Colorectal cancer",
    "Colorectal Polyps"                  = "Colorectal polyps",
    "Breast Cancer"                      = "Breast cancer",
    "Brain Tumor"                        = "Brain tumor",
    "Brain Metastasis"                   = "Brain metastases",
    "Thyroid Cancer"                     = "Thyroid cancer",
    "Endometrial Cancer"                 = "Endometrial cancer",
    "Gastric Cancer"                     = "Gastric cancer")

  ## PRJNA626591 reports glioma, meningioma and brain metastasis against one
  ## control group.  So that no control is used twice it contributes a single
  ## comparison, "Brain Tumor" (glioma + meningioma, displayed as "Brain tumor"),
  ## and brain metastasis is left out; see `shared_control_rule` in
  ## Analysis/0_preprocessing.R.
  fix_label <- function(x) dplyr::recode(x, !!!rename_map)

  ## Feature set and dataset list come from the processed object the analysis was
  ## fitted on, rather than being recomputed here, so the table cannot drift from
  ## the fit when the filter constants change.  Point ANALYSIS_FILE at the object
  ## the current analysis uses.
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

  ## Count only the samples the analysis was fitted on.  The sample-level filter
  ## in Analysis/0_preprocessing.R removes runs with no read in any analysis
  ## genus, so meta_final still holds a few runs that meta_filter does not.
  for (k in keep_ds) {
    in_fit <- as.character(mt[[k]]$`Run ID`) %in% as.character(a$meta_filter[[k]]$`Run ID`)
    stopifnot(nrow(otu[[k]]) == nrow(mt[[k]]),
              sum(in_fit) == nrow(a$meta_filter[[k]]))
    mt[[k]]  <- mt[[k]][in_fit, , drop = FALSE]
    otu[[k]] <- otu[[k]][in_fit, , drop = FALSE]
  }

  pretty_cov <- c(age = "Age", sex = "Sex", BMI = "BMI", country = "Country")

  tab <- bind_rows(lapply(names(otu), function(k) {
    d  <- otu[[k]]; md <- mt[[k]]
    adj <- ca[[k]]
    adj_vars <- if (is.null(adj) || ncol(adj) == 0) "--" else
      paste(sort(unname(pretty_cov[colnames(adj)])), collapse = ", ")
    assay <- unique(as.character(md$`Assay type`))
    assay <- ifelse(assay == "16", "16S", assay)
    tibble(
      `Tumor type`         = unname(fix_label(ctx_of(k))),
      `Project ID`         = gsub("-", ", ", as.character(md$`Project ID`[1])),
      `Assay type`         = paste(sort(unique(assay)), collapse = ", "),
      `Adjusted variables` = adj_vars,
      `No. cases`          = sum(md$`Phenotype name` != "Health"),
      `No. controls`       = sum(md$`Phenotype name` == "Health"),
      `No. taxa`           = length(intersect(feature_ID,
                                              colnames(d)[colMeans(d != 0) >= 0.1]))
    )
  })) %>% arrange(`Tumor type`, `Project ID`)

  print(as.data.frame(tab), row.names = FALSE)

  ids <- unlist(lapply(mt, function(z) as.character(z$`Run ID`)))
  cat("\nrows:", nrow(tab),
      "| projects:", length(unique(tab$`Project ID`)),
      "| tumour types:", length(unique(tab$`Tumor type`)),
      "| distinct samples:", length(unique(ids)),
      "| column sum:", sum(tab$`No. cases`) + sum(tab$`No. controls`), "\n")
  cat("assay mix:\n"); print(table(tab$`Assay type`))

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
    "\\begin{tabular}{llllrrr}",
    "\\toprule",
    "Tumor type & Project ID & Assay type & Adjusted variables & No. cases & No. controls & No. taxa \\\\",
    "\\midrule",
    body,
    "\\bottomrule",
    "\\end{tabular}",
    "}",
    paste0("\\caption*{\\footnotesize The analysis comprises ", nrow(tab),
           " case--control comparisons from ", length(unique(tab$`Project ID`)),
           " projects across ", length(unique(tab$`Tumor type`)), " tumor types and ",
           n_distinct, " samples, counted after sample- and feature-level filtering. ",
           share_txt,
           "Adjusted variables were selected per study by a within-study imbalance test; ",
           "``--'' denotes no adjustment. No. taxa is the number of genera estimable in ",
           "that study.}"),
    "\\end{table}")

  writeLines(tex, out_tex)
  cat("\nwritten:", out_tex, "and", out_csv, "\n")
