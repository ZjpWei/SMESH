# ============================================================================
#   0_preprocessing.R  --  inputs of the three real-data applications
# ============================================================================
#  Raw files under ./Data go in; the processed inputs of the association models
#  come out.  The three applications are independent, and each runs in its own
#  local() environment.
#
#  Run from the project root:  Rscript Analysis/0_preprocessing.R
#  To run only some of the applications, name them:
#                               Rscript Analysis/0_preprocessing.R GMrepo HGMT
#
#  OUTPUTS.  Each part writes to the folder the analyses read from
#  (GMrepo_analysis/Data, HGMT_analysis/Data, CRC_analysis/Data), and PART 3
#  also writes the simulation template to Simulation/Data.  Running this script
#  replaces the processed inputs there.
#
#  Rules common to the three applications
#    - samples with fewer than 2,000 sequencing reads are removed (pan-tumor:
#      samples whose pseudo-counts total less than 2,000; PART 2, step 4);
#    - a study is kept if it has at least 10 cases and 10 controls (pan-disease:
#      10 distinct specimens in each group, a specimen sequenced in several runs
#      counting once; PART 1, section A);
#    - relative abundances are converted to depth-scaled pseudo-counts
#      (relative abundance as a proportion x number of sequencing reads);
#    - a control sample enters one comparison only:
#        pan-disease  a project's controls are divided between its diseases, by
#                     participant (PART 1, step 3f of section A; seed 20262026)
#        pan-tumor    the one project that compares several tumour types with a
#                     single control group contributes one comparison
#                     (PART 2, `shared_control_rule`)
#        colorectal   a study's controls are divided between its stage strata
#                     (PART 3, step 6; seed 20252025)
#    - the taxa of an application are fixed before any association model: a
#      taxon is kept if its prevalence is above 10% in at least one study of a
#      context, in at least X contexts:
#        pan-disease  X = 9 of 12 diseases, applied in Analysis/3_summary_statistics.R
#        pan-tumor    X = 5 of 11 tumour types (PART 2, step 6)
#        colorectal   X = 23 of 26 strata, each stratum one study (PART 3, step 7)
# ============================================================================

  rm(list = ls())

  library(data.table)   # fread() and := in PART 1, step 0
  library(dplyr)
  library(openxlsx)
  library(jsonlite)
  library(readr)
  library(readxl)
  library(stringr)
  library(tidyr)
  library(tibble)
  library(purrr)

  if (!dir.exists("utility") || !dir.exists("Data"))
    stop("run this from the project root, e.g.  Rscript Analysis/0_preprocessing.R")

  ## Parts to run: all three unless some are named on the command line.
  parts <- commandArgs(trailingOnly = TRUE)
  if (!all(parts %in% c("GMrepo", "HGMT", "CRC")))
    stop("unknown part; choose from GMrepo, HGMT, CRC")
  run_part <- function(p) !length(parts) || p %in% parts


# ============================================================================
#   PART 1 - PAN-DISEASE (GMrepo)
# ============================================================================
#  Raw input (Data/GMrepo/):
#    species_abundance.txt.gz          GMrepo species-level relative abundance
#    GMrepo_comparisons_summary.xlsx   index of the GMrepo phenotype comparisons
#    GMrepo_runs_by_disease/*.tsv      run tables of the 12 diseases and of the
#                                      healthy controls
#    Project_meta/SraRunTable_*.csv    SRA run tables that give participant IDs
#    taxon_id_species_lookup.csv       NCBI taxon id -> species name
#    taxon_id_genus_lookup.csv         NCBI taxon id -> genus name
#
#  Output (GMrepo_analysis/Data/):
#    rel.abd.rds             per-study count matrix
#    covariate.interest.rds  disease indicator per sample
#    covariate.adjust.rds    covariates to adjust for, per study
#    cluster.rds             participant of each sample, for the studies in which
#                            a participant contributes several samples
#    *_genus.rds             the same four objects at genus level
#    control_allocation.csv  the disease each shared control is assigned to
#    sample_flow.csv         project-disease pairs, runs and specimens left after
#                            each step of section A, and the number removed
#    metadata_list.rds, abundance_list.rds
#                            the parsed download of step 0, read by section A
#    GMrepo_project_summary.xlsx
#                            one row per project-disease pair of the candidate
#                            projects
#    metadata_list_final.rds metadata of the studies kept in section A
#    confounder_test_report.xlsx, confounder_report_after_imputation.xlsx
#                            the covariate reports of section B
#
#  Steps
#    0.  parse the GMrepo download into one object per project-disease pair of
#        the candidate projects (`projects`)
#    A.  keep the shotgun metagenomic studies of the 12 diseases in the candidate
#        projects (`projects`) with at least 10 case and 10 control specimens and
#        100 prevalent species; remove samples with fewer than 2,000 reads;
#        remove the control runs of participants who also have case runs; divide
#        a project's controls between its diseases
#    B.  test the candidate covariates case vs control (age and sex in
#        `per_participant_projects`: one value per participant), impute partial
#        gaps, and convert relative abundance to depth-scaled pseudo-counts
#    C.  assemble the inputs of the association models, at species and genus level
#
#  Species names are read from the lookup table; NCBI is contacted only for a
#  taxon id missing from it.


if (run_part("GMrepo")) local({
## The 12 diseases of the pan-disease analysis.
Dis_lst <- c("Arthritis, Rheumatoid",
             "Colitis, Ulcerative",
             "Crohn Disease",
             "Diabetes Mellitus, Type 1",
             "Diabetes Mellitus, Type 2",
             "Fibromyalgia",
             "Kidney Failure, Chronic",
             "Obesity",
             "Psoriasis",
             "Fatigue Syndrome, Chronic",
             "Irritable Bowel Syndrome",
             "Non-alcoholic Fatty Liver Disease")

## The 25 candidate projects; section A applies the inclusion rules to them.
projects <- c("PRJEB37924", "PRJEB42155", "PRJEB55534", "PRJEB65297", "PRJEB76677",
              "PRJEB80379", "PRJNA1125836", "PRJNA356102", "PRJNA379741", "PRJNA398089",
              "PRJNA429990", "PRJNA449784", "PRJNA521587", "PRJNA604850", "PRJNA634145",
              "PRJNA686835", "PRJNA705217", "PRJNA751448", "PRJNA793776", "PRJNA813736",
              "PRJNA878603", "PRJNA896336", "PRJNA938297", "PRJNA983946", "PRJNA993675")

## Raw files are read from `in_dir`; everything this part writes goes to `out_dir`.
in_dir  <- "./Data/GMrepo"
out_dir <- "./GMrepo_analysis/Data"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## =========================================================================
## Step 0. Raw GMrepo download -> one object per project-disease pair
## =========================================================================
## Skipped when its three outputs already exist; delete them to parse the
## download again.

local({
  in_dir_gm  <- "./Data/GMrepo"
  runs_dir   <- file.path(in_dir_gm, "GMrepo_runs_by_disease")
  out_dir_gm <- "./GMrepo_analysis/Data"
  dir.create(out_dir_gm, showWarnings = FALSE, recursive = TRUE)

  produced <- file.path(out_dir_gm, c("metadata_list.rds", "abundance_list.rds",
                                      "GMrepo_project_summary.xlsx"))
  if (all(file.exists(produced))) {
    message("step 0: outputs present, skipping the raw parse")
    return(invisible(NULL))
  }
  message("step 0: parsing the raw GMrepo download")

  health_mesh   <- "D006262"                                     # "Health" phenotype
  health_file   <- file.path(runs_dir, paste0("all_runs_associated_with_", health_mesh, ".tsv"))
  prevalence_thresh <- 0.10

  dis_lst <- c("Arthritis, Rheumatoid",
               "Colitis, Ulcerative",
               "Crohn Disease",
               "Diabetes Mellitus, Type 1",
               "Diabetes Mellitus, Type 2",
               "Fibromyalgia",
               "Kidney Failure, Chronic",
               "Obesity",
               "Psoriasis",
               "Fatigue Syndrome, Chronic",
               "Irritable Bowel Syndrome",
               "Non-alcoholic Fatty Liver Disease")

  ## candidate covariates, listed for a project when recorded for any sample
  confounder_cols <- c(host_age                    = "Age",
                       sex                         = "Gender",
                       BMI                         = "BMI",
                       country                     = "Country",
                       diet                        = "Diet",
                       disease_stage               = "Disease_Stage",
                       Recent_Antibiotics_Use      = "Recent_Antibiotics_Use",
                       antibiotics_used            = "Antibiotics_Used",
                       Antibiotics_Dose            = "Antibiotics_Dose",
                       Days_Without_Antibiotics_Use = "Days_Without_Antibiotics_Use")

  ## ---------------------------------------------------------------------
  ## 1. Run tables of the 12 diseases
  ## ---------------------------------------------------------------------

  GMrepo_comparisons_summary <- read_excel(file.path(in_dir_gm, "GMrepo_comparisons_summary.xlsx"))

  file_sub <- GMrepo_comparisons_summary %>%
    dplyr::filter(phenotype2_term %in% dis_lst) %>%
    dplyr::distinct(phenotype2, phenotype2_term)

  meta_file_dir <- file.path(runs_dir,
                              paste0(gsub("[^A-Za-z0-9]+", "_", file_sub$phenotype2_term),
                                     "_",
                                     file_sub$phenotype2,
                                     ".tsv"))

  ## ---------------------------------------------------------------------
  ## 2. Species-level relative abundance (one row per run and species)
  ## ---------------------------------------------------------------------

  species_abundance <- fread(cmd = paste("gunzip -c", shQuote(file.path(in_dir_gm, "species_abundance.txt.gz"))))
  species_abundance <- species_abundance[taxon_rank_level == "species" & ncbi_taxon_id != -1]
  species_abundance[, taxon_col := paste0("taxon_", ncbi_taxon_id)]
  setkey(species_abundance, accession_id)

  ## Shared pool of healthy/control runs, subset per project below
  health_meta_all <- fread(health_file, colClasses = "character", na.strings = "")

  ## ---------------------------------------------------------------------
  ## 3. For each disease and analysed project: metadata, abundance matrix,
  ##    summary row
  ## ---------------------------------------------------------------------

  metadata_list  <- list()
  abundance_list <- list()
  summary_rows   <- list()

  for (i in seq_len(nrow(file_sub))) {

    mesh <- file_sub$phenotype2[i]
    term <- file_sub$phenotype2_term[i]
    meta_path <- meta_file_dir[i]

    if (!file.exists(meta_path)) {
      warning("Metadata file not found, skipping: ", meta_path)
      next
    }

    case_meta <- fread(meta_path, colClasses = "character", na.strings = "")
    case_meta[, sample_group := "disease"]

    for (proj in intersect(unique(case_meta$project_id), projects)) {

      proj_case <- case_meta[project_id == proj]
      proj_ctrl <- health_meta_all[project_id == proj]

      if (nrow(proj_ctrl) > 0) {
        proj_ctrl[, sample_group := "health"]
        proj_meta <- rbind(proj_case, proj_ctrl, fill = TRUE)
      } else {
        proj_meta <- proj_case
      }

      key <- paste0(proj, "_", mesh)

      ## ---- extract corresponding species-level abundance for this project's runs ----
      run_ids  <- unique(proj_meta$run_id)
      abund_sub <- species_abundance[.(run_ids), on = "accession_id", nomatch = 0]

      ## data.frame with 0 rows (not NULL) so this key stays present in
      ## abundance_list, aligned 1:1 with metadata_list, even with no data
      mat <- data.frame(accession_id = character(0))
      n_species      <- 0
      n_species_prev <- 0
      n_disease      <- 0
      n_health       <- 0

      if (nrow(abund_sub) > 0) {
        wide <- tidyr::pivot_wider(abund_sub,
                                    id_cols     = accession_id,
                                    names_from  = taxon_col,
                                    values_from = relative_abundance,
                                    values_fill = 0,
                                    values_fn   = sum)
        mat <- as.data.frame(wide)

        n_species      <- ncol(mat) - 1
        prevalence     <- colMeans(mat[, -1, drop = FALSE] > 0)
        n_species_prev <- sum(prevalence >= prevalence_thresh)

        ## Not every run in the metadata has a species-level profile (GMrepo
        ## profiles only runs that pass its quality control).  The metadata
        ## rows are aligned to the profiled runs, in the same order.
        proj_meta <- proj_meta[match(mat$accession_id, proj_meta$run_id)]

        n_disease <- sum(proj_meta$sample_group == "disease")
        n_health  <- sum(proj_meta$sample_group == "health")
      } else {
        proj_meta <- proj_meta[0]
      }

      ## ---- non-empty confounders present in this project's metadata ----
      avail_conf <- character(0)
      for (col in names(confounder_cols)) {
        if (col %in% names(proj_meta)) {
          vals <- proj_meta[[col]]
          if (any(!is.na(vals) & vals != "")) {
            avail_conf <- c(avail_conf, confounder_cols[[col]])
          }
        }
      }

      ## ---- sequencing/data type(s) present (Amplicon, Metagenomics, ...) ----
      exp_types <- proj_meta$experiment_type
      exp_types <- exp_types[!is.na(exp_types) & exp_types != ""]
      data_type <- paste(sort(unique(exp_types)), collapse = "; ")

      metadata_list[[key]]  <- proj_meta
      abundance_list[[key]] <- mat

      summary_rows[[key]] <- data.frame(
        project_id                  = proj,
        disease_name                = term,
        disease_mesh                = mesh,
        data_type                   = data_type,
        n_species                   = n_species,
        n_species_prevalence_filtered = n_species_prev,
        n_disease_samples           = n_disease,
        n_health_samples            = n_health,
        confounders                 = paste(avail_conf, collapse = "; "),
        stringsAsFactors            = FALSE
      )
    }
  }

  summary_df <- dplyr::bind_rows(summary_rows)

  ## ---------------------------------------------------------------------
  ## Save outputs
  ## ---------------------------------------------------------------------

  saveRDS(metadata_list,  file.path(out_dir_gm, "metadata_list.rds"))
  saveRDS(abundance_list, file.path(out_dir_gm, "abundance_list.rds"))
  openxlsx::write.xlsx(summary_df, file.path(out_dir_gm, "GMrepo_project_summary.xlsx"))

})

## =========================================================================
## A. Studies, samples and species
## =========================================================================

## ---------------------------------------------------------------------
## Objects written by step 0
## ---------------------------------------------------------------------

metadata_list  <- readRDS(file.path(out_dir, "metadata_list.rds"))
abundance_list <- readRDS(file.path(out_dir, "abundance_list.rds"))
project_summary <- read.xlsx(file.path(out_dir, "GMrepo_project_summary.xlsx"))

## ---------------------------------------------------------------------
## Keep the project-disease pairs of the candidate projects with shotgun
## metagenomic (species-level) data.
## ---------------------------------------------------------------------

keep_summary <- project_summary %>%
  dplyr::filter(disease_name %in% Dis_lst,
                data_type == "Metagenomics",
                n_species > 0,
                project_id %in% projects)

keep_keys <- paste0(keep_summary$project_id, "_", keep_summary$disease_mesh)

metadata_list_mgx  <- metadata_list[keep_keys]
abundance_list_mgx <- abundance_list[keep_keys]

## ---------------------------------------------------------------------
## Sample flow: after each step, the project-disease pairs, distinct runs and
## distinct specimens (BioSamples, `sample_id`) left.  A control shared by the
## diseases of a project is listed under each of them until step 3f, so runs and
## specimens are counted once across pairs.
## ---------------------------------------------------------------------

sample_flow <- list()
record_flow <- function(step, md_list) {
  run_ids  <- unique(unlist(lapply(md_list, function(md) md$run_id)))
  spec_ids <- unique(unlist(lapply(md_list, function(md) md$sample_id)))
  sample_flow[[length(sample_flow) + 1]] <<- data.frame(
    step = step, pairs = length(md_list), runs = length(run_ids),
    specimens = length(spec_ids), stringsAsFactors = FALSE)
}

record_flow("Shotgun metagenomic project-disease pairs of the 12 diseases", metadata_list_mgx)

## ---------------------------------------------------------------------
## Species names.  Abundance columns are "taxon_<ncbi_taxon_id>"; names come
## from the lookup table, and from NCBI Entrez for an id missing from it.
## ---------------------------------------------------------------------

taxon_ids <- unique(unlist(lapply(abundance_list_mgx, function(x) {
  sub("^taxon_", "", setdiff(colnames(x), "accession_id"))
})))

fetch_taxon_names <- function(taxon_ids, batch_size = 200, delay = 0.4) {
  chunks <- split(taxon_ids, ceiling(seq_along(taxon_ids) / batch_size))
  do.call(rbind, lapply(chunks, function(ids) {
    url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                  "?db=taxonomy&retmode=json&id=", paste(ids, collapse = ","))
    res  <- jsonlite::fromJSON(url)
    recs <- res$result[as.character(ids)]
    Sys.sleep(delay)
    data.frame(
      ncbi_taxon_id   = as.integer(ids),
      scientific_name = vapply(recs, function(r) r$scientificname %||% NA_character_, character(1)),
      rank            = vapply(recs, function(r) r$rank %||% NA_character_, character(1)),
      stringsAsFactors = FALSE
    )
  }))
}

lookup_path     <- file.path(in_dir,  "taxon_id_species_lookup.csv")

if (file.exists(lookup_path)) {
  taxon_lookup <- read.csv(lookup_path, stringsAsFactors = FALSE)
  missing_ids  <- setdiff(taxon_ids, taxon_lookup$ncbi_taxon_id)
  if (length(missing_ids) > 0) {
    taxon_lookup <- rbind(taxon_lookup, fetch_taxon_names(missing_ids))
  }
} else {
  taxon_lookup <- fetch_taxon_names(taxon_ids)
}

## ---------------------------------------------------------------------
## 1. Drop project-disease pairs without >= 10 case AND >= 10 control specimens
##    A specimen is a BioSample (`sample_id`): a specimen sequenced in several
##    runs counts once.  The same rule is applied again after every step that
##    removes runs.
## ---------------------------------------------------------------------

min_group_n <- 10

n_specimens   <- function(md, group) length(unique(md$sample_id[md$sample_group == group]))
group_size_ok <- function(md)
  n_specimens(md, "disease") >= min_group_n && n_specimens(md, "health") >= min_group_n

keep_keys2 <- keep_keys[vapply(metadata_list_mgx, group_size_ok, logical(1))]

metadata_list_f  <- metadata_list_mgx[keep_keys2]
abundance_list_f <- abundance_list_mgx[keep_keys2]

record_flow("At least 10 case and 10 control specimens", metadata_list_f)

## ---------------------------------------------------------------------
## 2. Drop species with zero prevalence, then drop project-disease pairs
##    left with fewer than 100 species
## ---------------------------------------------------------------------

min_species_n <- 100

abundance_list_f2 <- list()
for (key in names(abundance_list_f)) {
  mat <- abundance_list_f[[key]]
  species_cols <- setdiff(colnames(mat), "accession_id")
  prevalent <- species_cols[colSums(mat[, species_cols, drop = FALSE] > 0) > 0]

  if (length(prevalent) >= min_species_n) {
    abundance_list_f2[[key]] <- mat[, c("accession_id", prevalent), drop = FALSE]
  }
}

## ---------------------------------------------------------------------
## 3. Keep only metadata entries matching the filtered abundance data
## ---------------------------------------------------------------------

final_keys <- names(abundance_list_f2)

metadata_list_final  <- metadata_list_f[final_keys]
abundance_list_final <- abundance_list_f2[final_keys]

record_flow("At least 100 prevalent species", metadata_list_final)

## ---------------------------------------------------------------------
## 3b. Sequencing depth: nr_reads_sequenced, read as text in step 0, as a number
## ---------------------------------------------------------------------

for (key in names(metadata_list_final)) {
  metadata_list_final[[key]]$nr_reads_sequenced <-
    as.numeric(metadata_list_final[[key]]$nr_reads_sequenced)
}

## ---------------------------------------------------------------------
## 3c. Remove runs with fewer than 2,000 reads, then apply the >= 10 case /
##     >= 10 control specimens rule again
## ---------------------------------------------------------------------

depth_cut <- 2000

keep_rows <- function(x, i) if (inherits(x, "data.table")) x[i] else x[i, , drop = FALSE]
n_removed <- 0
for (key in names(metadata_list_final)) {
  md <- metadata_list_final[[key]]
  ok <- !is.na(md$nr_reads_sequenced) & md$nr_reads_sequenced >= depth_cut
  if (all(ok)) next
  n_removed <- n_removed + sum(!ok)
  metadata_list_final[[key]]  <- keep_rows(md, which(ok))
  abd <- abundance_list_final[[key]]
  abundance_list_final[[key]] <- keep_rows(abd, which(abd$accession_id %in% md$run_id[ok]))
}
grp_ok <- vapply(metadata_list_final, group_size_ok, logical(1))
metadata_list_final  <- metadata_list_final[grp_ok]
abundance_list_final <- abundance_list_final[grp_ok]
message("2,000-read filter: ", n_removed, " runs removed, ",
        sum(!grp_ok), " project-disease pairs dropped")
record_flow("Runs with at least 2,000 reads", metadata_list_final)

## ---------------------------------------------------------------------
## 3d. Participant of each run: the subject ID in the project's SRA run table
##     (`subject_id_sources`), the participant named in GMrepo's sample
##     description (`description_subject`), or otherwise the sample accession
##     (`sample_id`).  Steps 3e and 3f, section B and step 4 of section C use
##     this definition.
## ---------------------------------------------------------------------

subject_id_sources <- list(
  PRJNA993675 = list(file = "Project_meta/SraRunTable_PRJNA993675.csv", column = "subject"),
  PRJEB42155  = list(file = "Project_meta/SraRunTable_PRJEB42155.csv",  column = "host_subject_id"),
  PRJNA398089 = list(file = "Project_meta/SraRunTable_PRJNA398089.csv", column = "host_subject_id"),
  PRJNA604850 = list(file = "Project_meta/SraRunTable_PRJNA604850.csv", column = "host_subject_id")
)

subject_lookup <- lapply(subject_id_sources, function(src) {
  sra <- read.csv(file.path(in_dir, src$file), stringsAsFactors = FALSE, check.names = FALSE)
  setNames(sra[[src$column]], sra$Run)
})

## PRJEB37924 is a longitudinal study: GMrepo describes each run as
## "Participant <n> Sample <m>".
description_subject <- "PRJEB37924"
for (proj in description_subject) {
  keys <- names(metadata_list_final)[startsWith(names(metadata_list_final), paste0(proj, "_"))]
  desc <- unlist(lapply(keys, function(key) {
    md <- metadata_list_final[[key]]
    setNames(md$original_sample_description, md$run_id)
  }))
  stopifnot(length(desc) > 0, grepl("^Participant [0-9]+ Sample [0-9]+$", desc))
  subject_lookup[[proj]] <- sub(" Sample [0-9]+$", "", desc)
}

## Participant of each run in `run_ids`; `sample_ids` are the matching BioSamples.
donor_of <- function(proj, run_ids, sample_ids) {
  d <- if (proj %in% names(subject_lookup)) unname(subject_lookup[[proj]][run_ids]) else sample_ids
  d <- as.character(d)
  stopifnot(!anyNA(d), all(nzchar(d)))
  d
}

project_of <- function(keys) sub("_[^_]+$", "", keys)

## ---------------------------------------------------------------------
## 3e. A participant is a case or a control, not both.  The control runs of a
##     participant who also has case runs in the same project are removed (the
##     case runs are kept), and the >= 10 case / >= 10 control specimens rule
##     is applied again.
## ---------------------------------------------------------------------

removed_runs <- character(0)
for (proj in unique(project_of(names(metadata_list_final)))) {
  keys <- names(metadata_list_final)[project_of(names(metadata_list_final)) == proj]
  case_donors <- unique(unlist(lapply(keys, function(key) {
    md <- metadata_list_final[[key]]
    donor_of(proj, md$run_id, md$sample_id)[md$sample_group == "disease"]
  })))
  for (key in keys) {
    md   <- metadata_list_final[[key]]
    drop <- md$sample_group == "health" &
      donor_of(proj, md$run_id, md$sample_id) %in% case_donors
    if (!any(drop)) next
    removed_runs <- c(removed_runs, md$run_id[drop])
    metadata_list_final[[key]]  <- keep_rows(md, which(!drop))
    abd <- abundance_list_final[[key]]
    abundance_list_final[[key]] <- keep_rows(abd, which(abd$accession_id %in% md$run_id[!drop]))
  }
}
grp_ok <- vapply(metadata_list_final, group_size_ok, logical(1))
metadata_list_final  <- metadata_list_final[grp_ok]
abundance_list_final <- abundance_list_final[grp_ok]
message("participants with case and control runs: ", length(unique(removed_runs)),
        " control runs removed, ", sum(!grp_ok), " project-disease pairs dropped")
record_flow("Control runs of participants with case runs removed", metadata_list_final)

## ---------------------------------------------------------------------
## 3f. Controls shared between the diseases of one project
##
##     A project that studies several diseases has one control group, and each
##     control is used for one disease only:
##       - the controls are divided evenly between the project's diseases;
##       - if a disease would get fewer than `min_group_n` control specimens,
##         the disease with the fewest cases is left out and the other diseases
##         divide the controls;
##       - all samples of a participant go to the same disease, so no
##         participant enters two comparisons.
##     The division is random, with the seed set per project.
## ---------------------------------------------------------------------

control_split_seed <- 20262026

## Divide participants into `k` groups holding as equal a number of runs as
## possible.  Participants are taken largest first (equal sizes in random order),
## and each goes to the group with the fewest runs so far.
## Returns participant -> group.
split_donors <- function(donor, k) {
  size <- table(donor)
  load <- numeric(k)
  free <- sample(names(size))
  free <- free[order(-as.integer(size[free]), method = "radix")]   # stable: ties stay random
  grp  <- integer(0)
  for (d in free) {
    g <- which(load == min(load))
    g <- if (length(g) > 1) sample(g, 1) else g
    grp[d]  <- g
    load[g] <- load[g] + size[[d]]
  }
  grp
}

project_of_key  <- project_of(names(metadata_list_final))
shared_projects <- sort(names(which(table(project_of_key) > 1)))

control_allocation <- list()
dropped_pairs      <- character(0)

for (proj in shared_projects) {
  keys <- names(metadata_list_final)[project_of_key == proj]

  ## every run of the project, with its specimen and participant
  runs <- unique(do.call(rbind, lapply(keys, function(key) {
    md <- metadata_list_final[[key]]
    data.frame(key = key, run_id = md$run_id, specimen = md$sample_id, group = md$sample_group,
               donor = donor_of(proj, md$run_id, md$sample_id), stringsAsFactors = FALSE)
  })))
  specimen_of <- setNames(runs$specimen, runs$run_id)
  ctrl   <- unique(runs[runs$group == "health", c("run_id", "donor")])
  n_case <- vapply(keys, function(key)
    length(unique(runs$specimen[runs$key == key & runs$group == "disease"])), numeric(1))
  ## distinct control specimens assigned to each disease
  n_ctrl <- function(keys) vapply(keys, function(key)
    length(unique(specimen_of[ctrl$run_id[ctrl$assigned == key]])), numeric(1))

  repeat {
    if (length(keys) == 1) {
      ctrl$assigned <- keys
      break
    }
    ok <- length(unique(specimen_of[ctrl$run_id])) %/% length(keys) >= min_group_n
    if (ok) {
      set.seed(control_split_seed)
      grp <- split_donors(ctrl$donor, length(keys))
      ctrl$assigned <- keys[grp[ctrl$donor]]
      ok <- all(n_ctrl(keys) >= min_group_n)
    }
    if (ok) break
    drop          <- keys[which.min(n_case[keys])]
    dropped_pairs <- c(dropped_pairs, drop)
    keys          <- setdiff(keys, drop)
  }

  for (key in keys) {
    md   <- metadata_list_final[[key]]
    keep <- md$sample_group == "disease" | md$run_id %in% ctrl$run_id[ctrl$assigned == key]
    metadata_list_final[[key]]  <- keep_rows(md, which(keep))
    abd <- abundance_list_final[[key]]
    abundance_list_final[[key]] <- keep_rows(abd, which(abd$accession_id %in% md$run_id[keep]))
  }
  control_allocation[[proj]] <- data.frame(project_id = proj, ctrl, stringsAsFactors = FALSE)

  message(sprintf("  %-12s %3d controls from %3d participants -> %s", proj, nrow(ctrl),
                  length(unique(ctrl$donor)),
                  paste(sprintf("%s: %d", sub("^.*_", "", keys),
                                as.integer(table(factor(ctrl$assigned, levels = keys)))),
                        collapse = ", ")))
}

metadata_list_final  <- metadata_list_final[setdiff(names(metadata_list_final), dropped_pairs)]
abundance_list_final <- abundance_list_final[names(metadata_list_final)]
control_allocation   <- do.call(rbind, control_allocation)
rownames(control_allocation) <- NULL

record_flow("Shared controls divided; diseases whose share is under 10 control specimens dropped",
            metadata_list_final)

## Every comparison still meets the group-size rule, no run is used twice, no
## participant enters two comparisons, and no participant is both a case and a
## control.
stopifnot(all(vapply(metadata_list_final, group_size_ok, logical(1))))
stopifnot(!anyDuplicated(unlist(lapply(metadata_list_final, function(md) md$run_id))))
for (key in names(metadata_list_final)) {
  md <- metadata_list_final[[key]]
  d  <- donor_of(project_of(key), md$run_id, md$sample_id)
  stopifnot(!any(d[md$sample_group == "health"] %in% d[md$sample_group == "disease"]))
}
used <- do.call(rbind, lapply(
  names(metadata_list_final)[sub("_[^_]+$", "", names(metadata_list_final)) %in% shared_projects],
  function(key) {
    md   <- metadata_list_final[[key]]
    proj <- sub("_[^_]+$", "", key)
    data.frame(key = key, project = proj, donor = donor_of(proj, md$run_id, md$sample_id),
               stringsAsFactors = FALSE)
  }))
donor_keys <- tapply(used$key, paste(used$project, used$donor), function(x) length(unique(x)))
if (any(donor_keys > 1))
  stop("participants entering more than one comparison: ",
       paste(names(donor_keys)[donor_keys > 1], collapse = "; "))

message("shared controls: ", length(shared_projects), " projects split, ",
        length(dropped_pairs), " project-disease pairs dropped",
        if (length(dropped_pairs)) paste0(" (", paste(dropped_pairs, collapse = ", "), ")"),
        "; ", length(metadata_list_final), " pairs remain")

write.csv(control_allocation, file.path(out_dir, "control_allocation.csv"), row.names = FALSE)

## Sample flow of section A.  Analysis/3_summary_statistics.R later removes the
## samples with no read in any analysis species, and reports them.
sample_flow <- do.call(rbind, sample_flow)
sample_flow$pairs_removed     <- c(NA, -diff(sample_flow$pairs))
sample_flow$runs_removed      <- c(NA, -diff(sample_flow$runs))
sample_flow$specimens_removed <- c(NA, -diff(sample_flow$specimens))
write.csv(sample_flow, file.path(out_dir, "sample_flow.csv"), row.names = FALSE)
print(sample_flow, row.names = FALSE)

## ---------------------------------------------------------------------
## 4. Attach species names to the abundance data column names
##    ("Scientific name [taxon_id]"; falls back to "Unclassified [taxon_id]")
## ---------------------------------------------------------------------

label_species <- function(taxon_ids) {
  idx  <- match(as.integer(taxon_ids), taxon_lookup$ncbi_taxon_id)
  name <- taxon_lookup$scientific_name[idx]
  ifelse(is.na(name),
         paste0("Unclassified [", taxon_ids, "]"),
         paste0(name, " [", taxon_ids, "]"))
}

for (key in names(abundance_list_final)) {
  mat <- abundance_list_final[[key]]
  species_cols <- setdiff(colnames(mat), "accession_id")
  taxon_ids_col <- sub("^taxon_", "", species_cols)
  colnames(mat)[colnames(mat) %in% species_cols] <- label_species(taxon_ids_col)
  abundance_list_final[[key]] <- mat
}

## ---------------------------------------------------------------------
## 5. Move accession_id to rownames so the abundance data is numeric-only
## ---------------------------------------------------------------------

for (key in names(abundance_list_final)) {
  mat <- abundance_list_final[[key]]
  rownames(mat) <- mat$accession_id
  abundance_list_final[[key]] <- as.matrix(mat[, setdiff(colnames(mat), "accession_id"), drop = FALSE])
}

## ---------------------------------------------------------------------
## Save the selected studies, with species names
## ---------------------------------------------------------------------

saveRDS(metadata_list_final,  file.path(out_dir, "metadata_list_final.rds"))

## =========================================================================
## B. Covariates and depth-scaled pseudo-counts
## =========================================================================

## In this section `min_group_n` is the number of non-missing values a
## covariate needs in each group (case, control) to be tested; with fewer it is
## reported as not tested.
min_group_n <- 5

## ---------------------------------------------------------------------
## 1. Candidate covariates recorded in the metadata
## ---------------------------------------------------------------------

confounder_candidates <- c("host_age", "sex", "BMI", "country", "diet", "disease_stage",
                            "Recent_Antibiotics_Use", "antibiotics_used", "Antibiotics_Dose",
                            "Days_Without_Antibiotics_Use")

all_meta <- dplyr::bind_rows(metadata_list_final, .id = "project_disease")

is_present <- function(x) any(!is.na(x) & x != "")

confounders_present <- confounder_candidates[
  sapply(confounder_candidates, function(col) col %in% names(all_meta) && is_present(all_meta[[col]]))
]

cat("Confounders present anywhere in the final data:\n")
cat(paste(" -", confounders_present), sep = "\n")

## ---------------------------------------------------------------------
## 1b. One age and one sex per participant.  In the projects of
##     `per_participant_projects` a participant contributes several runs, and
##     the ages recorded with them can differ or be missing.  Every run of a
##     participant gets the median of the ages recorded with that participant's
##     runs, and the sex recorded with them (a participant has one).  The case
##     vs. control tests of age and sex (step 2) use one row per participant,
##     and a participant with no recorded age gets the median participant age
##     of their group (cases or controls) in that comparison (step 5).
## ---------------------------------------------------------------------

per_participant_projects   <- "PRJNA398089"
per_participant_covariates <- c("host_age", "sex")

per_participant <- function(key) project_of(key) %in% per_participant_projects
participants_of <- function(key, md) donor_of(project_of(key), md$run_id, md$sample_id)

for (key in names(metadata_list_final)[per_participant(names(metadata_list_final))]) {
  md    <- metadata_list_final[[key]]
  d     <- participants_of(key, md)
  age   <- suppressWarnings(as.numeric(md$host_age))
  p_age <- tapply(age, d, function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE))
  age   <- unname(p_age[d])
  md$host_age <- if (is.character(md$host_age)) ifelse(is.na(age), NA_character_, as.character(age)) else age
  sex   <- ifelse(is.na(md$sex) | md$sex == "", NA_character_, as.character(md$sex))
  p_sex <- tapply(sex, d, function(x) unique(x[!is.na(x)]), simplify = FALSE)
  if (any(lengths(p_sex) > 1))
    stop(key, ": participants with more than one recorded sex: ",
         paste(names(p_sex)[lengths(p_sex) > 1], collapse = ", "))
  p_sex <- vapply(p_sex, function(x) if (length(x)) x else NA_character_, character(1))
  md$sex <- unname(p_sex[d])
  metadata_list_final[[key]] <- md
}

## The values a covariate is tested on, with their group: one per run, or one
## per participant for age and sex in `per_participant_projects`.
test_input <- function(key, md, col) {
  if (col %in% per_participant_covariates && per_participant(key)) {
    first <- !duplicated(participants_of(key, md))
    return(list(values = md[[col]][first], group = md$sample_group[first]))
  }
  list(values = md[[col]], group = md$sample_group)
}

## ---------------------------------------------------------------------
## 2. Case vs. control test of each covariate, per project-disease pair
##    - continuous  -> Wilcoxon rank-sum test
##    - binary      -> Fisher's exact test (2x2)
##    - categorical -> Fisher's exact test with simulated p-value (>2 levels)
##    Each test uses the samples with a recorded value, and a covariate is
##    tested only if both groups have >= min_group_n of them.
## ---------------------------------------------------------------------

classify_confounder <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return("empty")
  n_levels <- length(unique(x))
  if (n_levels < 2) return("no_variance")
  numeric_x <- suppressWarnings(as.numeric(x))
  if (!any(is.na(numeric_x)) && n_levels > 2) return("continuous")
  if (n_levels == 2) return("binary")
  return("categorical")
}

test_confounder <- function(values, group, min_group_n) {
  keep <- !is.na(values) & values != "" & !is.na(group)
  values <- values[keep]
  group  <- group[keep]

  type <- classify_confounder(values)
  if (type %in% c("empty", "no_variance")) {
    return(list(p_value = NA_real_, type = type, note = "no usable variance"))
  }

  group_n <- table(group)
  if (length(group_n) < 2 || any(group_n < min_group_n)) {
    return(list(p_value = NA_real_, type = type, note = "insufficient non-missing samples in one or both groups"))
  }

  p_value <- switch(type,
    continuous = tryCatch(wilcox.test(as.numeric(values) ~ group, exact = FALSE)$p.value, error = function(e) NA_real_),
    binary     = tryCatch(fisher.test(table(group, values))$p.value, error = function(e) NA_real_),
    categorical = tryCatch(fisher.test(table(group, values), simulate.p.value = TRUE, B = 10000)$p.value,
                            error = function(e) NA_real_)
  )

  list(p_value = p_value, type = type, note = "tested")
}

confounder_test_results <- setNames(
  lapply(names(metadata_list_final), function(key) {
    md <- metadata_list_final[[key]]
    setNames(
      lapply(confounders_present, function(col) {
        x <- test_input(key, md, col)
        test_confounder(x$values, x$group, min_group_n)
      }),
      confounders_present
    )
  }),
  names(metadata_list_final)
)

## ---------------------------------------------------------------------
## 3. Covariates that differ between cases and controls (p <= 0.05), per
##    project-disease pair; NULL when none does or none could be tested
## ---------------------------------------------------------------------

sig_threshold <- 0.05

significant_confounders <- setNames(
  lapply(names(metadata_list_final), function(key) {
    res    <- confounder_test_results[[key]]
    pvals  <- sapply(res, function(r) r$p_value)
    sig    <- names(pvals)[!is.na(pvals) & pvals <= sig_threshold]
    if (length(sig) == 0) NULL else sig
  }),
  names(metadata_list_final)
)

## ---------------------------------------------------------------------
## 4. Covariate test report (xlsx): one row per project-disease pair and
##    covariate, with the p-value, whether it is significant, and the
##    proportion of samples with a recorded value
## ---------------------------------------------------------------------

disease_lookup <- unique(project_summary[, c("project_id", "disease_mesh", "disease_name")])

confounder_report <- dplyr::bind_rows(lapply(names(metadata_list_final), function(key) {
  md      <- metadata_list_final[[key]]
  res     <- confounder_test_results[[key]]
  n_total <- nrow(md)

  parts        <- strsplit(key, "_")[[1]]
  proj         <- parts[1]
  mesh         <- parts[2]
  disease_name <- disease_lookup$disease_name[disease_lookup$project_id == proj & disease_lookup$disease_mesh == mesh]
  if (length(disease_name) == 0) disease_name <- NA_character_

  dplyr::bind_rows(lapply(names(res), function(col) {
    r         <- res[[col]]
    non_na_n  <- sum(!is.na(md[[col]]) & md[[col]] != "")
    data.frame(
      project_id        = proj,
      disease_name       = disease_name,
      disease_mesh       = mesh,
      confounder         = col,
      p_value            = r$p_value,
      significant        = !is.na(r$p_value) & r$p_value <= sig_threshold,
      non_na_proportion  = round(non_na_n / n_total, 3),
      stringsAsFactors   = FALSE
    )
  }))
}))

write.xlsx(confounder_report, file.path(out_dir, "confounder_test_report.xlsx"))

## ---------------------------------------------------------------------
## 5. Impute partially missing covariates (median for continuous, mode for
##    binary and categorical) and add a "<col>_imputed" missingness indicator.
##    Covariates that are entirely missing or complete are left as they are.
##    Age in `per_participant_projects` (step 1b): a participant without a
##    recorded age gets the median participant age of their group (cases or
##    controls).
## ---------------------------------------------------------------------

impute_confounder <- function(x) {
  missing <- is.na(x) | x == ""

  if (length(x[!missing]) == 0 || !any(missing)) {
    return(list(imputed = x, missing_flag = as.integer(missing), method = NA_character_))
  }

  x_nonmiss <- x[!missing]
  type <- classify_confounder(x)

  if (type == "continuous") {
    fill   <- median(as.numeric(x_nonmiss))
    method <- "median"
  } else {
    fill   <- names(sort(table(x_nonmiss), decreasing = TRUE))[1]
    method <- "mode"
  }

  x[missing] <- as.character(fill)
  list(imputed = x, missing_flag = as.integer(missing), method = method)
}

## `x` holds one value per participant (step 1b); `participant` and `group` are
## those of each run.
impute_by_group_median <- function(x, participant, group) {
  missing <- is.na(x) | x == ""

  if (length(x[!missing]) == 0 || !any(missing)) {
    return(list(imputed = x, missing_flag = as.integer(missing), method = NA_character_))
  }

  first <- !duplicated(participant)
  fill  <- tapply(suppressWarnings(as.numeric(x[first])), group[first], median, na.rm = TRUE)
  stopifnot(!anyNA(fill[unique(group[missing])]))

  x[missing] <- as.character(fill[group[missing]])
  list(imputed = x, missing_flag = as.integer(missing), method = "group median, per participant")
}

imputation_info <- setNames(
  lapply(names(metadata_list_final), function(key) {
    md <- metadata_list_final[[key]]
    setNames(lapply(confounders_present, function(col) {
      if (col == "host_age" && per_participant(key))
        impute_by_group_median(md[[col]], participants_of(key, md), md$sample_group)
      else
        impute_confounder(md[[col]])
    }), confounders_present)
  }),
  names(metadata_list_final)
)

metadata_list_imputed <- setNames(
  lapply(names(metadata_list_final), function(key) {
    md   <- metadata_list_final[[key]]
    info <- imputation_info[[key]]
    for (col in confounders_present) {
      md[[col]] <- info[[col]]$imputed
      partially_missing <- any(info[[col]]$missing_flag == 1) && !all(info[[col]]$missing_flag == 1)
      if (partially_missing) {
        md[[paste0(col, "_imputed")]] <- info[[col]]$missing_flag
      }
    }
    md
  }),
  names(metadata_list_final)
)

## ---------------------------------------------------------------------
## 6. Covariate report after imputation: the case vs. control test on the
##    imputed data, next to the test before imputation and a test of whether
##    missingness differs between cases and controls.
## ---------------------------------------------------------------------

test_missingness_association <- function(missing_flag, group) {
  keep <- !is.na(group)
  missing_flag <- missing_flag[keep]
  group <- group[keep]
  if (length(unique(missing_flag)) < 2 || length(unique(group)) < 2) return(NA_real_)
  tryCatch(fisher.test(table(group, missing_flag))$p.value, error = function(e) NA_real_)
}

confounder_test_results_imputed <- setNames(
  lapply(names(metadata_list_imputed), function(key) {
    md <- metadata_list_imputed[[key]]
    setNames(
      lapply(confounders_present, function(col) {
        x <- test_input(key, md, col)
        test_confounder(x$values, x$group, min_group_n)
      }),
      confounders_present
    )
  }),
  names(metadata_list_imputed)
)

confounder_report_imputed <- dplyr::bind_rows(lapply(names(metadata_list_final), function(key) {
  md_before <- metadata_list_final[[key]]
  group     <- md_before$sample_group
  res_before <- confounder_test_results[[key]]
  res_after  <- confounder_test_results_imputed[[key]]
  info       <- imputation_info[[key]]
  n_total    <- nrow(md_before)

  parts        <- strsplit(key, "_")[[1]]
  proj         <- parts[1]
  mesh         <- parts[2]
  disease_name <- disease_lookup$disease_name[disease_lookup$project_id == proj & disease_lookup$disease_mesh == mesh]
  if (length(disease_name) == 0) disease_name <- NA_character_

  dplyr::bind_rows(lapply(confounders_present, function(col) {
    n_missing <- sum(info[[col]]$missing_flag)
    data.frame(
      project_id                     = proj,
      disease_name                   = disease_name,
      disease_mesh                   = mesh,
      confounder                     = col,
      imputation_method              = info[[col]]$method,
      n_imputed                      = n_missing,
      non_na_proportion_before       = round((n_total - n_missing) / n_total, 3),
      missingness_assoc_with_group_p = test_missingness_association(info[[col]]$missing_flag, group),
      p_value_before                 = res_before[[col]]$p_value,
      significant_before             = !is.na(res_before[[col]]$p_value) & res_before[[col]]$p_value <= sig_threshold,
      p_value_after                  = res_after[[col]]$p_value,
      significant_after              = !is.na(res_after[[col]]$p_value) & res_after[[col]]$p_value <= sig_threshold,
      stringsAsFactors                = FALSE
    )
  }))
}))

write.xlsx(confounder_report_imputed, file.path(out_dir, "confounder_report_after_imputation.xlsx"))

## ---------------------------------------------------------------------
## 7. Depth-scaled pseudo-counts: relative abundance (%) / 100 x
##    nr_reads_sequenced (the number of reads sequenced for the run, as
##    recorded by GMrepo), rounded.
## ---------------------------------------------------------------------

abundance_list_counts <- setNames(
  lapply(names(abundance_list_final), function(key) {
    mat   <- abundance_list_final[[key]]
    md    <- metadata_list_final[[key]]
    depth <- md$nr_reads_sequenced[match(rownames(mat), md$run_id)]
    round(sweep(mat, MARGIN = 1, STATS = depth / 100, FUN = "*"))
  }),
  names(abundance_list_final)
)

## =========================================================================
## C. Inputs of the association models: rel.abd, covariate.interest,
##    covariate.adjust and cluster
## =========================================================================

count_list <- abundance_list_counts
study_ids  <- names(count_list)

## ---------------------------------------------------------------------
## 1. rel.abd: one sample x feature count matrix per study (study = one
##    project-disease pair), no missing values by construction.
## ---------------------------------------------------------------------

rel.abd <- setNames(lapply(study_ids, function(key) count_list[[key]]), study_ids)

stopifnot(all(sapply(rel.abd, function(m) !anyNA(m))))

## ---------------------------------------------------------------------
## 2. covariate.interest: one sample x 1 numeric matrix per study (disease
##    status: 1 = disease/case, 0 = health/control), row order matched to
##    rel.abd for that study.
## ---------------------------------------------------------------------

covariate.interest <- setNames(lapply(study_ids, function(key) {
  md           <- metadata_list_imputed[[key]]
  sample_order <- rownames(rel.abd[[key]])
  group        <- md$sample_group[match(sample_order, md$run_id)]

  matrix(as.numeric(group == "disease"), ncol = 1,
         dimnames = list(sample_order, "disease"))
}), study_ids)

stopifnot(all(sapply(covariate.interest, function(m) !anyNA(m))))

## ---------------------------------------------------------------------
## 3. covariate.adjust: one sample x covariate data frame per study, with the
##    covariates that differ between cases and controls in that study (section
##    B, step 3), taken from the imputed metadata so that no value is missing.
##    Continuous covariates are numeric, categorical ones factors.  A study
##    without such a covariate gets a data frame with no columns, row-aligned
##    to rel.abd.
## ---------------------------------------------------------------------

covariate.adjust <- setNames(lapply(study_ids, function(key) {
  md           <- metadata_list_imputed[[key]]
  sample_order <- rownames(rel.abd[[key]])
  md           <- md[match(sample_order, md$run_id), ]

  cols <- significant_confounders[[key]]
  if (is.null(cols)) {
    return(data.frame(row.names = sample_order))
  }

  df <- as.data.frame(lapply(cols, function(col) {
    x         <- md[[col]]
    numeric_x <- suppressWarnings(as.numeric(x))
    if (!anyNA(numeric_x)) numeric_x else factor(x)
  }))
  names(df)    <- cols
  rownames(df) <- sample_order
  df
}), study_ids)

stopifnot(all(sapply(covariate.adjust, function(df) ncol(df) == 0 || !anyNA(df))))

## ---------------------------------------------------------------------
## 4. cluster: the participant of each sample (defined in step 3d of section
##    A), for the studies in which a participant contributes more than one
##    sample.  Runs that share a sample accession are the same sample sequenced
##    more than once.  Studies without repeated samples are not in the list, and
##    their samples are treated as independent.
## ---------------------------------------------------------------------

cluster_candidates <- lapply(study_ids, function(key) {
  md           <- metadata_list_imputed[[key]]
  sample_order <- rownames(rel.abd[[key]])
  proj         <- strsplit(key, "_")[[1]][1]

  if (proj %in% names(subject_lookup)) {
    run_ids     <- md$run_id[match(sample_order, md$run_id)]
    cluster_ids <- subject_lookup[[proj]][run_ids]
  } else {
    cluster_ids <- md$sample_id[match(sample_order, md$run_id)]
  }

  if (anyDuplicated(cluster_ids) == 0) return(NULL)
  setNames(cluster_ids, sample_order)
})
names(cluster_candidates) <- study_ids

cluster <- cluster_candidates[!sapply(cluster_candidates, is.null)]

cat("Studies with correlated samples:\n")
for (key in names(cluster)) {
  n_runs   <- length(cluster[[key]])
  n_groups <- length(unique(cluster[[key]]))
  source   <- if (strsplit(key, "_")[[1]][1] %in% names(subject_lookup)) "participant" else "BioSample"
  cat(sprintf(" - %-25s %d runs -> %d clusters  [%s]\n", key, n_runs, n_groups, source))
}
if (length(cluster) == 0) cat(" (none found)\n")

## ---------------------------------------------------------------------
## Save
## ---------------------------------------------------------------------

saveRDS(rel.abd,             file.path(out_dir, "rel.abd.rds"))
saveRDS(covariate.interest,  file.path(out_dir, "covariate.interest.rds"))
saveRDS(covariate.adjust,    file.path(out_dir, "covariate.adjust.rds"))
saveRDS(cluster,             file.path(out_dir, "cluster.rds"))

## ---------------------------------------------------------------------
## 5. Genus-level copies, for the taxonomic-resolution sensitivity analysis
##    (5_gmrepo_sensitivity.R): the same samples, covariates and grouping, with
##    the species counts summed within genus.  A species is mapped to its genus
##    through the NCBI lineage, not by its name ("[Clostridium] symbiosum" is
##    genus Otoolea).
## ---------------------------------------------------------------------

genus_lookup   <- read.csv(file.path(in_dir, "taxon_id_genus_lookup.csv"),
                           stringsAsFactors = FALSE, colClasses = "character")
taxid_to_genus <- setNames(genus_lookup$genus_name, genus_lookup$species_taxon_id)

rel.abd_genus <- lapply(rel.abd, function(M) {
  genus <- unname(taxid_to_genus[sub(".*\\[(\\d+)\\]$", "\\1", colnames(M))])
  genus[is.na(genus) | genus == ""] <- "Unclassified"
  t(rowsum(t(M), genus))
})

saveRDS(rel.abd_genus,       file.path(out_dir, "rel.abd_genus.rds"))
saveRDS(covariate.interest,  file.path(out_dir, "covariate.interest_genus.rds"))
saveRDS(covariate.adjust,    file.path(out_dir, "covariate.adjust_genus.rds"))
saveRDS(cluster,             file.path(out_dir, "cluster_genus.rds"))

})


# ============================================================================
#   PART 2 - PAN-TUMOR (HGMT)
# ============================================================================
#  Raw input (Data/HGMT/):
#    13059_2025_3865_MOESM1_ESM.xlsx   Table S4 of the HGMT paper: one row per
#                                      project batch, with the assay type and
#                                      the case and control phenotypes
#    Bacteria_<batch>.txt              genus profiles, from
#                                      https://mai.fudan.edu.cn/hgmt
#    selected_project_<batch>.txt      per-sample metadata
#    <project>.csv                     SRA run table: read depth, and the sample
#                                      attributes used by `drop_runs`
#
#  Output (HGMT_analysis/Data/):
#    HGMT_16S.Rdata            otu_final, meta_final, covariate.adjust
#    HGMT_analysis.Rdata       otu_filter, meta_filter, covariate.adjust_filter,
#                              feature_ID
#
#  Steps
#    1. take the 16S batches of Table S4 of the analysed projects (`projects`),
#       one batch per project
#    2. per project: read the genus profiles and metadata; keep one stool
#       profile per participant and only the clinical case and control samples
#       (`drop_runs`); convert relative abundance (%) to depth-scaled
#       pseudo-counts (% / 100 x reads); form one case-control comparison per
#       analysed tumour type (`tumour_types`, `shared_control_rule`)
#    3. keep comparisons with at least 10 cases and 10 controls
#    4. remove samples whose pseudo-counts total less than 2,000
#    5. choose the covariates to adjust for, per comparison, by a case-control
#       imbalance test
#    6. keep genera with prevalence above 10% in at least one comparison of a
#       tumour type, in at least `min_types` tumour types


if (run_part("HGMT")) local({
  ## ---- configuration ---------------------------------------------------------
  hgmt_dir     <- "./Data/HGMT"
  table_s4     <- "./Data/HGMT/13059_2025_3865_MOESM1_ESM.xlsx"
  out_raw      <- "./HGMT_analysis/Data/HGMT_16S.Rdata"
  out_filtered <- "./HGMT_analysis/Data/HGMT_analysis.Rdata"
  dir.create(dirname(out_raw), showWarnings = FALSE, recursive = TRUE)

  min_group_n  <- 10     # minimum cases and controls per comparison
  depth_cut    <- 2000   # minimum total pseudo-count per sample
  prev_cut     <- 0.1    # within-study prevalence a genus must exceed
  min_types    <- 5      # number of tumour types it must reach it in
  adjust_alpha <- 0.05   # a covariate with imbalance p-value <= this is adjusted for

  ## The 11 tumour types of the pan-tumor analysis (step 2).
  tumour_types <- c("Acute Lymphoblastic Leukemia",
                    "Brain Tumor",
                    "Breast Cancer",
                    "Colorectal Cancer",
                    "Endometrial Cancer",
                    "Esophageal Squamous Cell Carcinoma",
                    "Gastric Cancer",
                    "Hepatocellular Carcinoma",
                    "Melanoma",
                    "Non-Small-Cell Lung Cancer",
                    "Thyroid Cancer")

  ## The analysed projects (step 1).
  projects <- c("PRJDB11246", "PRJDB11845", "PRJEB26531", "PRJEB35665", "PRJEB36789",
                "PRJEB37635", "PRJEB50080", "PRJEB53415", "PRJNA284542", "PRJNA290926",
                "PRJNA383849", "PRJNA421352", "PRJNA428932", "PRJNA430990", "PRJNA445640",
                "PRJNA453829", "PRJNA477766", "PRJNA478252", "PRJNA626591", "PRJNA658160",
                "PRJNA698746", "PRJNA763872", "PRJNA796956", "PRJNA833670")

  ## Runs left out (step 2), selected from the attributes in the project's SRA
  ## run table, so that each comparison holds one stool profile per participant
  ## and only the clinical case and control samples.  Each function takes the
  ## run table and returns the runs to leave out.
  drop_runs <- list(
    ## three preparations per woman (unsorted, IgA-positive, IgA-negative):
    ## the unsorted one is kept
    PRJNA383849 = function(rt) rt$Run[rt$Category != "Pre"],
    ## cases: only current carcinoma (sample names "carcinoma<n>") is kept;
    ## controls: "HC<n>"
    PRJNA453829 = function(rt) rt$Run[!grepl("^(carcinoma|HC)[0-9]+$", rt$`Sample Name`)],
    ## controls: the transport-validation cards of five UK volunteers are left
    ## out, and so is a repeat run ("<sample>.R") of a sample that also has its
    ## first run
    PRJEB36789 = function(rt) {
      first <- rt$Sample_name[rt$Repeated_sample == "N"]
      rt$Run[rt$sample_type == "UK control" |
               (rt$Repeated_sample == "Y" & sub("\\.R$", "", rt$Sample_name) %in% first)]
    },
    ## specimens (BioSamples) sequenced twice: the run with more bases is kept
    PRJNA290926 = function(rt) {
      rt <- rt[order(-rt$Bases), ]
      rt$Run[duplicated(rt$BioSample)]
    },
    ## controls: the one-year follow-up specimens of the siblings are left out
    PRJNA421352 = function(rt) rt$Run[rt$condition == "Healthy Control-1Y"])

  ## MeSH-style phenotype names -> the labels used throughout the analysis.
  phenotype_label <- c(
    "Breast Neoplasms"                              = "Breast Cancer",
    "Carcinoma, Hepatocellular"                     = "Hepatocellular Carcinoma",
    "Carcinoma, Non-Small-Cell Lung"                = "Non-Small-Cell Lung Cancer",
    "Colorectal Neoplasms"                          = "Colorectal Cancer",
    "Endometrial Neoplasms"                         = "Endometrial Cancer",
    "Precursor Cell Lymphoblastic Leukemia-Lymphoma" = "Acute Lymphoblastic Leukemia",
    "Stomach Neoplasms"                             = "Gastric Cancer",
    "Thyroid Neoplasms"                             = "Thyroid Cancer")

  ## Each control is used in one comparison.  PRJNA626591 compares three brain
  ## tumour types with one group of 18 controls, too few to divide: glioma and
  ## meningioma form one comparison, "Brain Tumor", against all 18 controls.
  ## Its third tumour type is not in `tumour_types` and is not used.
  ##   merge  labels combined into one comparison   as    its label
  shared_control_rule <- list(
    PRJNA626591 = list(merge = c("Glioma", "Meningioma"), as = "Brain Tumor"))


# =============================================================================
#  1. Batches to read
# =============================================================================
#  Table S4 lists one row per project batch.  WGS batches are dropped, and where
#  a project has several batches the first is kept, so each analysed project
#  contributes once.

  table_S4 <- read_excel(table_s4, sheet = "Table S4")
  tab_S4   <- table_S4 %>% filter(Assay_type != "WGS")

  proj_ids  <- unique(tab_S4$batch)
  base_proj <- str_extract(proj_ids, "PRJ[A-Z0-9]+")
  proj_ids_single <- proj_ids[!duplicated(base_proj)]
  proj_ids_single <- proj_ids_single[str_extract(proj_ids_single, "PRJ[A-Z0-9]+") %in% projects]
  stopifnot(setequal(str_extract(proj_ids_single, "PRJ[A-Z0-9]+"), projects))
  message("Table S4: ", nrow(table_S4), " rows -> ", nrow(tab_S4),
          " non-WGS -> ", length(proj_ids_single), " projects")


# =============================================================================
#  2. Read each project and split into case-control comparisons
# =============================================================================

  meta_lst <- list(); otu_lst <- list()

  for (pid in proj_ids_single) {

    meta <- read_tsv(file.path(hgmt_dir, paste0("selected_project_", pid, ".txt")),
                     skip = 1, show_col_types = FALSE)

    ## A batch that mixes assays keeps its majority assay, and a batch whose
    ## runs are then not 16S is skipped.
    if (length(unique(meta$`Assay type`)) > 1) {
      tmp <- table(meta$`Assay type`)
      meta <- meta[meta$`Assay type` == names(tmp)[which.max(tmp)], ]
    }
    if (!all(meta$`Assay type` %in% c("16", "16S"))) {
      message("  skipped ", pid, ": runs are ", paste(unique(meta$`Assay type`), collapse = "/"),
              ", not 16S")
      next
    }

    Bacteria <- read.delim(file.path(hgmt_dir, paste0("Bacteria_", pid, ".txt")))

    ## The SRA run table is per project, so strip any batch suffix.
    seqdat <- read_csv(file.path(hgmt_dir, paste0(strsplit(pid, "_")[[1]][1], ".csv")),
                       show_col_types = FALSE)
    seqdat <- seqdat %>% transmute(Run, depth = Bases / AvgSpotLen) %>% column_to_rownames("Run")
    seqdat <- seqdat %>% filter(!is.na(depth))

    ## ---- runs left out (`drop_runs`)
    base_pid <- strsplit(pid, "_")[[1]][1]
    if (base_pid %in% names(drop_runs)) {
      run_table <- read_csv(file.path(hgmt_dir, paste0(base_pid, ".csv")),
                            show_col_types = FALSE, name_repair = "unique_quiet")
      drop <- drop_runs[[base_pid]](run_table)
      message("  ", pid, ": ", sum(meta$`Run ID` %in% drop), " of ", nrow(meta), " runs left out")
      meta <- meta[!meta$`Run ID` %in% drop, ]
    }

    ## ---- align metadata and profiles
    common_runs  <- intersect(meta$`Run ID`, unique(Bacteria$Run.ID))
    meta_sub     <- meta %>% filter(`Run ID` %in% common_runs)
    bacteria_sub <- Bacteria[Bacteria$Run.ID %in% common_runs, ]

    ## ---- collapse the lineage string to genus and pivot to a matrix
    genus_mat <- bacteria_sub %>%
      mutate(genus = str_remove(str_extract(Taxa, "g__[^|]+"), "g__"),
             genus = ifelse(is.na(genus), "Unknown_genus", genus)) %>%
      group_by(Run.ID, genus) %>%
      summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(names_from = genus, values_from = Abundance, values_fill = 0) %>%
      column_to_rownames("Run.ID") %>%
      as.matrix()

    ## ---- relative abundance (%) / 100 x read depth -> depth-scaled pseudo-counts
    shared_ID <- intersect(rownames(genus_mat), rownames(seqdat))
    genus_mat <- genus_mat[shared_ID, ] / 100 * seqdat[shared_ID, "depth"]
    meta_sub  <- meta_sub[meta_sub$`Run ID` %in% shared_ID, ]

    ## ---- one case-control comparison per tumour phenotype
    if (!"Health" %in% meta_sub$`Phenotype name`) next
    comps <- lapply(setdiff(unique(meta_sub$`Phenotype name`), "Health"), function(pdis)
      list(label = if (pdis %in% names(phenotype_label)) phenotype_label[[pdis]] else pdis,
           pheno = pdis))

    ## a project whose tumour types would share its controls (see the rule above)
    rule <- shared_control_rule[[pid]]
    if (!is.null(rule)) {
      lab <- vapply(comps, function(x) x$label, character(1))
      stopifnot(all(rule$merge %in% lab))
      comps <- c(comps[!lab %in% rule$merge],
                 list(list(label = rule$as,
                           pheno = unlist(lapply(comps[lab %in% rule$merge], function(x) x$pheno)))))
      message("  ", pid, ": ", paste(rule$merge, collapse = " + "), " -> ", rule$as)
    }

    for (cp in comps) {
      if (!cp$label %in% tumour_types) next

      rows <- meta_sub$`Phenotype name` %in% c(cp$pheno, "Health")
      key  <- paste0(pid, "_", cp$label)
      meta_lst[[key]] <- meta_sub[rows, ]
      otu_lst[[key]]  <- genus_mat[meta_sub$`Run ID`[rows], ]
    }
  }
  message("case-control comparisons built: ", length(otu_lst))


# =============================================================================
#  3-4. Group-size and depth filters
# =============================================================================

  meta_lst <- keep(meta_lst, function(df) {
    tab <- table(df$`Phenotype name`)
    n_health  <- ifelse(is.na(tab["Health"]), 0, tab["Health"])
    n_disease <- sum(tab[names(tab) != "Health"])
    n_health >= min_group_n && n_disease >= min_group_n
  })
  otu_lst <- otu_lst[names(meta_lst)]
  message("after the >=", min_group_n, "/", min_group_n, " filter: ", length(otu_lst))

  otu_final <- map(otu_lst, function(X) {
    X <- as.matrix(X)
    if (nrow(X) && ncol(X)) X <- X[rowSums(X, na.rm = TRUE) >= depth_cut, , drop = FALSE]
    X
  })
  otu_final  <- keep(otu_final, ~ ncol(.x) > 0 && nrow(.x) > 0)
  meta_final <- mapply(function(m, o) m[m$`Run ID` %in% rownames(o), , drop = FALSE],
                       meta_lst[names(otu_final)], otu_final, SIMPLIFY = FALSE)
  message("after the depth filter: ", length(otu_final), " comparisons, ",
          sum(vapply(otu_final, nrow, integer(1))), " samples")


# =============================================================================
#  5. Covariates to adjust for, chosen per comparison
# =============================================================================
#  A covariate is adjusted for only where it is recorded and differs between
#  cases and controls; adjusting on a covariate that is balanced adds noise, and
#  one that is entirely missing cannot be used at all.

  check_confounders <- function(meta,
                                vars_quant = c("age", "BMI"),
                                vars_qual  = c("country", "sex")) {
    meta <- meta %>%
      filter(!is.na(`Phenotype name`)) %>%
      mutate(DiseaseStatus = ifelse(`Phenotype name` == "Health", "Health", "Disease"))

    bind_rows(lapply(c(vars_quant, vars_qual), function(v) {
      blank <- function(x) { x <- as.character(x); x[x %in% c("", " ", "NA", "N/A", "na")] <- NA; x }
      if (!v %in% colnames(meta))
        return(tibble(variable = v, missing_status = "not_present", p_value = NA_real_, adjust = FALSE))
      x <- blank(meta[[v]])
      if (all(is.na(x)))
        return(tibble(variable = v, missing_status = "all_NA", p_value = NA_real_, adjust = FALSE))

      st <- ifelse(any(is.na(x)), "partial_NA", "complete")
      d  <- meta %>% mutate(tmp = x) %>% filter(!is.na(tmp))
      if (n_distinct(d$DiseaseStatus) < 2)
        return(tibble(variable = v, missing_status = st, p_value = NA_real_, adjust = FALSE))

      p <- if (v %in% vars_qual) {
        tryCatch(fisher.test(table(d$DiseaseStatus, d$tmp))$p.value, error = function(e) NA_real_)
      } else {
        d <- d %>% mutate(tmp = suppressWarnings(as.numeric(tmp))) %>% filter(!is.na(tmp))
        if (!nrow(d) || n_distinct(d$DiseaseStatus) < 2) NA_real_
        else tryCatch(wilcox.test(tmp ~ DiseaseStatus, data = d)$p.value, error = function(e) NA_real_)
      }
      tibble(variable = v, missing_status = st, p_value = p,
             adjust = !is.na(p) && p <= adjust_alpha)
    }))
  }

  conf <- imap(meta_final, ~ check_confounders(.x) %>% mutate(Study = .y, .before = 1)) %>%
    bind_rows()

  covariate.adjust <- list()
  for (d in names(otu_final)) {
    ci <- conf %>% filter(Study == d)
    ## Only covariates recorded for every sample of the comparison are used.
    use <- ci$variable[ci$adjust & ci$missing_status == "complete"]
    if (!length(use)) next

    cv <- meta_final[[d]] %>% column_to_rownames("Run ID")
    cv <- as.data.frame(cv[, use, drop = FALSE])

    ## A numeric entry that is not a number is replaced by the mean of the
    ## covariate.
    for (v in intersect(use, c("age", "BMI"))) {
      cv[[v]] <- suppressWarnings(as.numeric(cv[[v]]))
      cv[[v]][is.na(cv[[v]])] <- mean(cv[[v]], na.rm = TRUE)
    }
    if ("country" %in% use) cv$country <- as.factor(cv$country)
    covariate.adjust[[d]] <- cv
  }
  message("comparisons with covariate adjustment: ", length(covariate.adjust),
          " of ", length(otu_final))

  save(otu_final, meta_final, covariate.adjust, file = out_raw)


# =============================================================================
#  6. Genus prevalence filter, applied across tumour types
# =============================================================================

  tumour <- str_remove(names(otu_final), "^PRJ[A-Z0-9-]+(?:_(?:16S|WGS|PE|SE))?_")

  ## Each control is used in one comparison.
  ctrl_runs <- unlist(lapply(meta_final, function(m) m$`Run ID`[m$`Phenotype name` == "Health"]))
  if (anyDuplicated(ctrl_runs))
    stop("controls shared between comparisons; add the project to ",
         "`shared_control_rule`: ",
         paste(unique(str_extract(names(ctrl_runs)[duplicated(ctrl_runs)], "^PRJ[A-Z0-9-]+")),
               collapse = ", "))

  per_type <- lapply(unique(tumour), function(l)
    unique(unlist(lapply(otu_final[tumour == l],
                         function(d) colnames(d)[colMeans(d != 0) > prev_cut]))))
  feature_ID <- names(which(table(unlist(per_type)) >= min_types))
  message("tumour types: ", length(unique(tumour)), " | genera retained: ", length(feature_ID))

  otu_filter <- lapply(otu_final, function(d) {
    x <- d[, intersect(colnames(d), feature_ID), drop = FALSE]
    x[rowSums(x) > 0, , drop = FALSE]
  })
  meta_filter <- lapply(names(otu_filter), function(d) {
    m <- meta_final[[d]]; rownames(m) <- m$`Run ID`; m[rownames(otu_filter[[d]]), ]
  })
  names(meta_filter) <- names(otu_filter)

  covariate.adjust_filter <- lapply(names(otu_filter), function(l) {
    if (is.null(covariate.adjust[[l]])) NULL
    else covariate.adjust[[l]][rownames(otu_filter[[l]]), , drop = FALSE]
  })
  names(covariate.adjust_filter) <- names(otu_filter)
  covariate.adjust_filter <- compact(covariate.adjust_filter)

  save(otu_filter, meta_filter, covariate.adjust_filter, feature_ID, file = out_filtered)

  message("\nwritten:")
  message("  ", out_raw)
  message("  ", out_filtered, "  (", length(otu_filter), " comparisons x ",
          length(feature_ID), " genera)")

})


# ============================================================================
#   PART 3 - COLORECTAL NEOPLASIA
# ============================================================================
#  Raw input (Data/CRC/):
#    sequence/             per-study SRA and ENA run tables, for the read count
#    metadata/             per-study sample metadata (12 studies)
#    metaphlan4_profiles/  per-study MetaPhlAn 4 relative-abundance profiles
#
#  Output:
#    CRC_analysis/Data/CRC_strata.Rdata      otu_data_sp, meta_data_sp
#    CRC_analysis/Data/CRC_analysis.Rdata    otu_filter, meta_filter, depth
#    Simulation/Data/CRC_template.Rdata      simulation template: the strata of
#                                            step 6, ordered by stage
#
#  Steps
#    1.  read the number of sequencing reads of each sample
#    2.  read the metadata; remove samples with fewer than 2,000 reads
#    3.  convert the species-level MetaPhlAn profiles to depth-scaled
#        pseudo-counts
#    4.  split each study into adenoma, early CRC (AJCC stage 0-II) and late CRC
#        (stage III-IV) strata, each against the study's controls
#    5.  keep strata with at least 10 cases and 10 controls
#    6.  divide each study's controls between its strata
#    7.  keep species with prevalence above 10% in at least 23 strata


if (run_part("CRC")) local({
  ## ---- configuration ---------------------------------------------------------
  seq_dir   <- "./Data/CRC/sequence"
  meta_dir  <- "./Data/CRC/metadata"
  prof_dir  <- "./Data/CRC/metaphlan4_profiles"
  out_dir   <- "./CRC_analysis/Data"

  min_group_n <- 10     # minimum samples per disease category within a stratum
  depth_cut   <- 2000   # minimum sequenced reads per sample
  prev_cut    <- 0.1    # within-stratum prevalence a species must exceed
  min_strata  <- 23     # number of strata a species must reach it in

  early_stage <- c("0", "I", "II")
  late_stage  <- c("III", "IV")

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# =============================================================================
#  1. Sequencing depth
# =============================================================================
#  The run tables come from two archives with different column names, and some
#  studies identify their samples differently; each branch maps the study's
#  identifier onto the sample id of the metadata.

  seqdata <- NULL
  for (d in dir(seq_dir)) {
    p <- file.path(seq_dir, d)

    if (length(strsplit(d, "_tsv")[[1]]) == 2) {          # ENA file report
      tmp <- read.delim(p, row.names = 1)
      tmp <- if (d == "filereport_read_run_PRJEB7774_tsv.txt") {
        tmp %>% transmute(sample_ID = paste0("SID", sample_alias), reads = read_count)
      } else {
        tmp %>% transmute(sample_ID = sample_alias, reads = read_count)
      }
    } else {                                              # SRA run table
      tmp <- read.csv(p)
      tmp <- if (d %in% c("SraRunTable_PRJNA531273.csv", "SraRunTable_PRJNA397112.csv")) {
        tmp %>% transmute(sample_ID = paste0("GupDM_", Sample.Name), reads = round(Bases / AvgSpotLen))
      } else if (d %in% c("SraRunTable_PRJNA1167935.csv")) {
        tmp %>% transmute(sample_ID = Sample.Name, reads = round(Bases / AvgSpotLen))
      } else if (d == "SraRunTable_PRJNA1237248.csv") {
        tmp %>% transmute(sample_ID = Library.Name, reads = round(Bases / AvgSpotLen))
      } else {
        tmp %>% transmute(sample_ID = BioSample, reads = round(Bases / AvgSpotLen))
      }
    }
    seqdata <- rbind(seqdata, tmp)
  }
  message("depth records: ", nrow(seqdata))


# =============================================================================
#  2. Metadata, with the read count attached
# =============================================================================
#  A sample without a read count cannot be converted to pseudo-counts and is
#  not used.

  metadata <- list()
  for (d in dir(meta_dir)) {
    id  <- sub(".tsv", "", sub(".*__", "", d))
    tmp <- read.delim(file.path(meta_dir, d), row.names = 1)

    metadata[[id]] <- tmp %>%
      rownames_to_column("sample_ID") %>%
      inner_join(seqdata %>% group_by(sample_ID) %>%
                   summarise(read_count = sum(reads), .groups = "drop"),
                 by = "sample_ID") %>%
      column_to_rownames("sample_ID")

    ## Samples with fewer than `depth_cut` reads are removed; the >= `min_group_n`
    ## rule is applied per stratum in step 5.
    metadata[[id]] <- metadata[[id]][metadata[[id]]$read_count >= depth_cut, , drop = FALSE]
  }
  message("studies with metadata: ", length(metadata))


# =============================================================================
#  3. MetaPhlAn profiles -> species-level pseudo-counts
# =============================================================================
#  A MetaPhlAn profile lists every taxonomic rank, each summing to 100%.  The
#  species rows are taken, rescaled by their total and multiplied by the
#  sample's read count.

  countdata_species <- list()
  for (d in dir(prof_dir)) {
    id  <- sub(".tsv", "", sub(".*__", "", d))
    cnt <- read.delim(file.path(prof_dir, d), row.names = 1)

    colnames(cnt) <- gsub("\\.", "-", colnames(cnt))

    match_id <- rownames(metadata[[id]])
    sp <- cnt[str_which(rownames(cnt), "\\|s__[^|]+$"), , drop = FALSE]
    sp <- (t(sp) / colSums(sp))[match_id, , drop = FALSE] * metadata[[id]][, "read_count"]

    colnames(sp) <- paste0("s_", sub(".*s__", "", colnames(sp)))
    countdata_species[[id]] <- sp
  }
  message("studies with profiles: ", length(countdata_species))


# =============================================================================
#  4. Study-stage strata
# =============================================================================
#  A stratum is one neoplasia stage within one study, compared with that study's
#  controls.  Studies without controls contribute nothing, and carcinoma cases
#  without an AJCC stage are not used.

  otu_data_sp <- list(); meta_data_sp <- list()

  for (d in names(metadata)) {
    md <- metadata[[d]]
    if (!"Control" %in% md$Disease) next

    take <- function(keep, tag) {
      m <- md %>%
        transmute(SampleID = Sample.Source.ID, Disease, Age, BMI, Sex,
                  Group = as.numeric(Disease != "Control"),
                  Tumor.Staging.AJCC, Primary.Tumor.Location, Study.name) %>%
        filter(keep)
      key <- paste0(d, ":", tag)
      meta_data_sp[[key]] <<- m
      otu_data_sp[[key]]  <<- countdata_species[[d]][m$SampleID, , drop = FALSE]
    }

    if ("Adenoma" %in% md$Disease)
      take(md$Disease %in% c("Adenoma", "Control"), "Adenoma")

    if (any(c(early_stage, late_stage) %in% md$Tumor.Staging.AJCC)) {
      take(md$Disease %in% c("colorectal carcinoma", "Control") &
             (md$Tumor.Staging.AJCC %in% early_stage | md$Disease == "Control"), "early")
      take(md$Disease %in% c("colorectal carcinoma", "Control") &
             (md$Tumor.Staging.AJCC %in% late_stage  | md$Disease == "Control"), "late")
    }
  }


# =============================================================================
#  5. Drop strata with fewer than `min_group_n` in any disease category
# =============================================================================
#  Done before the controls are divided (step 6), so a study with one remaining
#  stratum keeps all its controls there.

  keep <- vapply(meta_data_sp, function(m) all(table(m$Disease) >= min_group_n), logical(1))
  meta_data_sp <- meta_data_sp[keep]
  otu_data_sp  <- otu_data_sp[keep]
  message("strata retained: ", length(otu_data_sp), " of ", length(keep))


# =============================================================================
#  6. Partition each study's controls across its surviving strata
# =============================================================================
#  Step 4 gives every stratum its study's full control set.  The controls are
#  then divided so that each is used in one stratum only, in proportion to the
#  strata's case counts and with at least `min_group_n` per stratum.

  ## ---- divide the controls ----------------------------------------------------
  ## Shares are rounded, raised to at least `min_group_n`, and the rounding
  ## difference is taken from the largest share.  The controls of each study are
  ## permuted at random (seed 20252025, studies in turn) and cut into the shares.

  partition_seed <- 20252025
  set.seed(partition_seed)

  multi_study <- names(which(table(sub(":.*$", "", names(meta_data_sp))) > 1))
  for (d in multi_study) {
    tmp_id <- which(sub(":.*$", "", names(meta_data_sp)) == d)
    cont   <- sapply(meta_data_sp[tmp_id], function(x) table(x$Disease))[1, ]
    cont_c <- sapply(meta_data_sp[tmp_id], function(x) table(x$Disease))[2, 1]
    prop   <- round(cont / sum(cont) * cont_c)
    prop   <- pmax(prop, min_group_n)
    prop[which.max(prop)] <- prop[which.max(prop)] - (sum(prop) - cont_c)

    Control_ID <- sample(meta_data_sp[[tmp_id[1]]]$SampleID[
      meta_data_sp[[tmp_id[1]]]$Disease == "Control"])
    for (dd in seq_along(prop)) {
      cases <- meta_data_sp[[tmp_id[dd]]]$SampleID[
        meta_data_sp[[tmp_id[dd]]]$Disease != "Control"]
      ctrls <- if (dd == 1) Control_ID[seq_len(prop[1])]
               else Control_ID[(1 + sum(prop[1:(dd-1)])):sum(prop[1:dd])]
      IDs <- c(cases, ctrls)
      m <- meta_data_sp[[tmp_id[dd]]]
      rownames(m) <- as.character(m$SampleID)
      meta_data_sp[[tmp_id[dd]]] <- m[as.character(IDs), ]
      otu_data_sp[[tmp_id[dd]]]  <- otu_data_sp[[tmp_id[dd]]][as.character(IDs), , drop = FALSE]
    }
  }

  message("samples after partition: ", sum(vapply(meta_data_sp, nrow, integer(1))),
          " (each control used once)")

  ## Species absent from every sample of a stratum are dropped from its table.
  otu_data_sp <- lapply(otu_data_sp, function(d) d[, colSums(d != 0) > 0, drop = FALSE])

  save(otu_data_sp, meta_data_sp, file = file.path(out_dir, "CRC_strata.Rdata"))

  ## ---- simulation template ----------------------------------------------------
  ## Analysis/1_simulation_stage1.R and 2_simulation_stage2.R use these strata as
  ## templates: the same two objects, strata ordered by stage (adenoma, early,
  ## late) and within a stage in the order above.  Each replicate samples its
  ## strata in random order, so the allocation of strata to clusters is random.
  sim_dir <- "./Simulation/Data"
  dir.create(sim_dir, showWarnings = FALSE, recursive = TRUE)
  stage <- sub(".*:", "", names(otu_data_sp))
  sim <- new.env()
  sim$otu_data_sp  <- otu_data_sp[order(match(stage, c("Adenoma", "early", "late")))]
  sim$meta_data_sp <- meta_data_sp[names(sim$otu_data_sp)]
  save(list = c("otu_data_sp", "meta_data_sp"), envir = sim,
       file = file.path(sim_dir, "CRC_template.Rdata"))


# =============================================================================
#  7. Species prevalence filter, applied across strata
# =============================================================================

  feature_ID <- names(which(table(unlist(lapply(otu_data_sp, function(d)
    colnames(d)[colMeans(d != 0) > prev_cut]))) >= min_strata))
  message("species retained: ", length(feature_ID))

  otu_filter <- lapply(otu_data_sp, function(d) {
    x <- d[, intersect(colnames(d), feature_ID), drop = FALSE]
    x[rowSums(x) > 0, , drop = FALSE]
  })

  ## `depth`: a sample's total pseudo-count over all species, its read count
  meta_filter <- list(); depth <- list()
  for (d in names(otu_filter)) {
    meta_filter[[d]] <- meta_data_sp[[d]][rownames(otu_filter[[d]]), ]
    depth[[d]]       <- rowSums(otu_data_sp[[d]][rownames(otu_filter[[d]]), , drop = FALSE])
  }

  save(otu_filter, meta_filter, depth, file = file.path(out_dir, "CRC_analysis.Rdata"))

  message("\nwritten to ", out_dir, ":")
  message("  CRC_strata.Rdata    ", length(otu_data_sp), " strata")
  message("  CRC_analysis.Rdata  ", length(otu_filter), " strata x ", length(feature_ID), " species")
  message("  ", file.path(sim_dir, "CRC_template.Rdata"), "  (simulation template)")

})
