# =============================================================================
#   Make_TableS3.R  --  Supplementary Table S3 (colorectal neoplasia)
# =============================================================================
#  One row per study-stage stratum used in the colorectal neoplasia analysis
#  (26 strata from 12 studies).
#
#  STUDY NAMES.  The SegataLab repository names its files with
#  curatedMetagenomicData-style dataset identifiers (WirbelJ_2018, YuJ_2015,
#  NSHII, ...).  The table gives each study two names instead, both defined
#  below: the label drawn in Figure 6 (`study_fig`) and the designation of
#  Piccinno et al. (2025) (`study_paper`), which cites a study by its
#  publication year and numbers the cohorts sequenced there.  The year or the
#  name differs from the identifier for:
#
#      repository file        Piccinno et al. (2025)
#      ------------------     ----------------------
#      WirbelJ_2018       ->  Wirbel, J. (2019)
#      YuJ_2015           ->  Yu, J. (2017)
#      ONCOBIOME_IIGM_CZ  ->  Cohort 3
#      ONCOBIOME_IIGM_IT  ->  Cohort 4
#      NSHII              ->  Cohort 5 (Nurses' Health Study II, NHSII)
#      IIGM_TU            ->  Cohort 6
#
#  "No. taxa" is the number of species with an estimable PALM association in
#  that stratum (non-missing estimate in Summary_stat_SMESH.Rdata), the same
#  definition as Tables S1 and S2.  It can be smaller than the number of the 273
#  species merely present there, because a species is estimated only where its
#  prevalence in the stratum is above 10%.
#
#  Columns follow the Table S3 layout of the paper:
#    CRC stage | Project ID (the label drawn in Figure 6)
#              | Project ID in original paper (Piccinno et al. 2025)
#              | No. cases | No. controls | No. taxa
#
#  Writes ./Figure/TableS3_colorectal.tex and ./Figure/TableS3_colorectal.csv.
# =============================================================================

  rm(list = ls())
  suppressMessages(library(dplyr))

  out_tex <- "./Figure/TableS3_colorectal.tex"
  out_csv <- "./Figure/TableS3_colorectal.csv"
  dir.create("./Figure", showWarnings = FALSE, recursive = TRUE)

  lo <- function(f, nm) { e <- new.env(); load(f, envir = e); get(nm, envir = e) }
  md  <- lo("CRC_analysis/Data/CRC_strata.Rdata", "meta_data_sp")
  ot  <- lo("CRC_analysis/Data/CRC_strata.Rdata", "otu_data_sp")
  mdl <- lo("CRC_analysis/CRC_loso/Model2_SMESH_s100.Rdata", "SMESH_model")
  ss  <- lo("CRC_analysis/Data/Summary_stat_SMESH.Rdata", "summary_stat_filter")
  keep <- rownames(mdl$disease$W)
  stopifnot(all(keep %in% names(ss)))

  ## The 273 analysis species: prevalence above 10% in at least 23 strata, the
  ## rule of Analysis/0_preprocessing.R.
  feature_ID <- names(which(table(unlist(lapply(ot, function(d)
    colnames(d)[colMeans(d != 0) > 0.1]))) >= 23))

  ## Two names per study.
  ##
  ##  study_paper : the designation used by Piccinno et al. (2025).
  ##
  ##  study_fig   : the short label drawn in Figure 6.  It carries the
  ##                publication year (WirbelJ_2019, YuJ_2017), the NHSII
  ##                abbreviation and shorter cohort names.  MUST match the
  ##                `rename_study` map in Rscript/Figure6.R - if one changes,
  ##                change the other.
  study_paper <- c(
    "FengQ_2015"        = "Feng, Q. (2015)",
    "GuptaA_2019"       = "Gupta, A. (2019)",
    "VogtmannE_2016"    = "Vogtmann, E. (2016)",
    "WirbelJ_2018"      = "Wirbel, J. (2019)",
    "YachidaS_2019"     = "Yachida, S. (2019)",
    "YangJ_2020"        = "Yang, J. (2020)",
    "YuJ_2015"          = "Yu, J. (2017)",
    "ZellerG_2014"      = "Zeller, G. (2014)",
    "ONCOBIOME_IIGM_CZ" = "Cohort 3",
    "ONCOBIOME_IIGM_IT" = "Cohort 4",
    "NSHII"             = "Cohort 5",
    "IIGM_TU"           = "Cohort 6")

  study_fig <- c(
    "FengQ_2015"        = "FengQ_2015",
    "GuptaA_2019"       = "GuptaA_2019",
    "VogtmannE_2016"    = "VogtmannE_2016",
    "WirbelJ_2018"      = "WirbelJ_2019",
    "YachidaS_2019"     = "YachidaS_2019",
    "YangJ_2020"        = "YangJ_2020",
    "YuJ_2015"          = "YuJ_2017",
    "ZellerG_2014"      = "ZellerG_2014",
    "ONCOBIOME_IIGM_CZ" = "IIGM_CZ",
    "ONCOBIOME_IIGM_IT" = "IIGM_IT",
    "NSHII"             = "NHSII",
    "IIGM_TU"           = "IIGM_TU")

  stage_label <- c(Adenoma = "Adenoma", early = "Early", late = "Late")

  tab <- bind_rows(lapply(keep, function(k) {
    z <- md[[k]]; d <- ot[[k]]
    sid <- sub(":.*$", "", k)
    tibble(
      `CRC stage`     = unname(stage_label[sub("^.*:", "", k)]),
      `Project ID`    = unname(study_fig[sid]),
      `Project ID in original paper` = unname(study_paper[sid]),
      `No. cases`     = sum(z$Group == 1),
      `No. controls`  = sum(z$Group == 0),
      `No. taxa`      = length(intersect(feature_ID,
                                         rownames(ss[[k]]$est)[!is.na(ss[[k]]$est[, 1])]))
    )
  })) %>%
    mutate(`CRC stage` = factor(`CRC stage`, levels = c("Adenoma", "Early", "Late"))) %>%
    arrange(`CRC stage`, `Project ID in original paper`)

  if (anyNA(tab$`Project ID`) || anyNA(tab$`Project ID in original paper`))
    stop("unmapped study identifier")

  print(as.data.frame(tab), row.names = FALSE)
  ids <- unlist(lapply(md[keep], function(z) as.character(z$SampleID)))
  cat("\nstrata:", nrow(tab), "| studies:", length(unique(tab$`Project ID`)),
      "| samples:", length(unique(ids)),
      "| column sum:", sum(tab$`No. cases`) + sum(tab$`No. controls`), "\n")

  write.csv(tab, out_csv, row.names = FALSE)

  esc  <- function(x) gsub("_", "\\\\_", as.character(x))
  body <- apply(tab, 1, function(r) paste0(paste(esc(r), collapse = " & "), " \\\\"))

  tex <- c(
    "\\begin{table}[H]",
    "\\centering",
    "\\setlength{\\tabcolsep}{4pt}",
    "\\renewcommand{\\arraystretch}{0.82}",
    "\\caption*{{\\bf{Table S3}}: List of studies for the colorectal neoplasia application.}",
        "\\resizebox{\\textwidth}{!}{",
    "\\begin{tabular}{lllrrr}",
    "\\toprule",
    paste0("CRC stage & Project ID & Project ID in original paper ",
           "\\cite{piccinno2025pooled} & No. cases & No. controls & No. taxa \\\\"),
    "\\midrule",
    body,
    "\\bottomrule",
    "\\end{tabular}",
    "}",
    paste0("\\caption*{\\footnotesize The analysis comprises ", nrow(tab),
           " study--stage strata from ", length(unique(tab$`Project ID`)), " studies (",
           format(length(unique(ids)), big.mark = ","), " samples), counted after sample- ",
           "and feature-level filtering. Controls were divided between the stage strata of ",
           "a study, so no sample appears in more than one row. No. taxa is the number of ",
           "the ", length(feature_ID), " analysis species with prevalence above 10\\% in ",
           "that stratum.}"),
    "\\end{table}")

  writeLines(tex, out_tex)
  cat("\nwritten:", out_tex, "and", out_csv, "\n")
