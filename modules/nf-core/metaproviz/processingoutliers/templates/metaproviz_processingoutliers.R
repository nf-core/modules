#!/usr/bin/env Rscript
# =============================================================================
# metaproviz_processingoutliers.R: outlier sample detection step of the MetaProViz processing chain
#
# Approach: MetaProViz::outlier_detection() works in rounds, at most 10. Each round runs a PCA of the samples that are left,
# chooses the number of principal components at the knee of the scree plot and flags the samples whose Hotelling's T2 value
# on these components is above the limit for --hotellins_confidence (default 0.99; Hotelling, 1931,
# https://doi.org/10.1214/aoms/1177732979; Tracy et al., 1992, https://doi.org/10.1080/00224065.1992.12015232). The
# metabolite values are not changed. The Conditions column is optional, it only colors the PCA plots.
#
# The flagged samples are marked in the column Outliers of the sample metadata and removed from the output data, unless
# --remove_outliers is FALSE. An Outliers column of the input with other values is kept as Outliers_v1. Metabolites with zero
# variance are excluded from the PCA.
#
# With very few samples the test cannot run. All samples are then kept and marked as "not tested".
#
# Pool/QC samples must be removed before this module, they are not detected here. The data should be filtered, imputed
# and normalized first.
#
# Outputs, all named <prefix>.<suffix>: the SE (or three tables if output_format is tsv or csv), outlier_samples.tsv,
# zero_variance_features.tsv, plots.rds, the HTML report and the log.
# =============================================================================


set.seed(42)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(magrittr)
  library(ggplot2); library(SummarizedExperiment); library(S4Vectors)
})

suppressPackageStartupMessages(library(MetaProViz))

# ── PARSE PARAMETERS FROM NEXTFLOW ──────────────────────────────────────────
as_bool <- function(x) toupper(as.character(x)) %in% c("TRUE", "T", "1", "YES")
# Empty optional inputs arrive as "", "null" or "[]".
nullify <- function(x) if (is.null(x) || x == "" || x == "null" || x == "[]") NULL else x

# Options in list_opts hold a comma-separated list. Their value is everything after the option name, split at the
# commas, so names with spaces need no quoting. A name with a comma goes in double quotes.
parse_args <- function(x, list_opts = character(0)) {
  if (is.null(x) || !nzchar(trimws(x))) return(list())
  args_list <- unlist(strsplit(x, ' ?--')[[1]])[-1]
  parsed <- list()
  for (a in args_list) {
    nm <- scan(text = a, what = 'character', quiet = TRUE, nmax = 1)
    if (length(nm) == 0) next
    if (nm %in% list_opts) {
      rest <- trimws(sub("^[^[:space:]]+", "", a))
      parsed[[nm]] <- scan(text = rest, what = 'character', sep = ",", quote = '"', strip.white = TRUE, quiet = TRUE)
    } else {
      z <- scan(text = a, what = 'character', quiet = TRUE)
      length(z) <- 2
      if (!is.na(z[2])) parsed[[z[1]]] <- z[2]
    }
  }
  parsed
}

# Defaults of all options, overwritten by the ones in task.ext.args.
opt <- list(
  conditions_col       = "Conditions",
  biorep_col           = "Biological_Replicates",
  hotellins_confidence = "0.99",
  remove_outliers      = "TRUE"
)
# R raw string: quotes and apostrophes inside the arguments (feature names like 5'-AMP) cannot break the R code.
args_opt <- parse_args(r"---($task.ext.args)---", list_opts = character(0))
invalid_opts <- setdiff(names(args_opt), names(opt))   # reported below, once the log exists
for (ao in setdiff(names(args_opt), invalid_opts)) opt[[ao]] <- args_opt[[ao]]

# The inputs of the process, empty for the shape that is not used.
se_path             <- nullify('$se_rds')
data_matrix_path    <- nullify('$data_matrix')
feature_matrix_path <- nullify('$feature_matrix')
sample_matrix_path  <- nullify('$sample_matrix')
conditions_col       <- opt\$conditions_col
biorep_col           <- opt\$biorep_col
hotellins_confidence <- suppressWarnings(as.numeric(opt\$hotellins_confidence))
remove_outliers      <- as_bool(opt\$remove_outliers)

# Output files are named <prefix>.<suffix>.
prefix <- ifelse('$task.ext.prefix' == 'null', '$meta.id', '$task.ext.prefix')
# output_format is a val input of the module. se: the SE as one RDS. tsv/csv: three files (data, feature and sample
# matrix), the same shape as the input matrices. An empty value means se.
output_format_in   <- trimws('$output_format')
output_format      <- if (output_format_in %in% c("", "null", "[]")) "se" else tolower(output_format_in)
se_out             <- if (output_format == "se") paste0(prefix, ".outliers.rds") else
  paste0(prefix, ".outliers", c(".data_matrix.", ".feature_matrix.", ".sample_matrix."), output_format)
outliers_out       <- paste0(prefix, ".outlier_samples.tsv")
zerovar_out        <- paste0(prefix, ".zero_variance_features.tsv")
plots_out          <- paste0(prefix, ".plots.rds")
report_out         <- paste0(prefix, ".report.html")
log_out            <- paste0(prefix, ".log")

# ── LOGGING ─────────────────────────────────────────────────────────────────
log_lines <- character(0); warn_count <- 0; err_count <- 0
log_msg <- function(level = "INFO", ...) {
  txt <- paste0("[", level, "] ", paste(..., sep = ""))
  log_lines <<- c(log_lines, txt); message(txt)
  if (level == "WARN")  warn_count <<- warn_count + 1
  if (level == "ERROR") err_count  <<- err_count  + 1
}
log_section <- function(title) {
  sep <- paste(rep("─", 60), collapse = "")
  log_lines <<- c(log_lines, "", sep, paste0("  ", title), sep)
  message(sep, "\\n  ", title, "\\n", sep)
}
flush_log <- function(path = log_out) {
  writeLines(c(log_lines, "",
    sprintf("SUMMARY: %d warning(s), %d error(s)", warn_count, err_count)), path)
}
# abort() writes the error to the log, saves the log and stops the run.
abort <- function(...) { log_msg("ERROR", ...); flush_log(); stop(paste0(...), call. = FALSE) }
# Escapes text for the HTML report.
esc <- function(x) gsub(">", "&gt;", gsub("<", "&lt;",
                    gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE), fixed = TRUE)
png_to_b64 <- function(p, w = 8, h = 5) {
  tmp <- tempfile(fileext = ".png")
  ggplot2::ggsave(tmp, plot = p, width = w, height = h, dpi = 100,
                  units = "in", bg = "white")
  raw <- readBin(tmp, "raw", n = file.info(tmp)\$size); unlink(tmp)
  paste0("data:image/png;base64,", base64enc::base64encode(raw))
}

if (length(invalid_opts) > 0)
  abort("Invalid option", if (length(invalid_opts) > 1) "s" else "", ": ", paste0("--", invalid_opts, collapse = ", "),
        ". The options are: ", paste0("--", names(opt), collapse = ", "), ".")
if (is.na(hotellins_confidence) || hotellins_confidence <= 0 || hotellins_confidence >= 1)
  abort("--hotellins_confidence must be a number between 0 and 1, not '", opt\$hotellins_confidence, "'.")
if (!toupper(opt\$remove_outliers) %in% c("TRUE", "T", "1", "YES", "FALSE", "F", "0", "NO"))
  abort("--remove_outliers must be TRUE (T, 1, yes) or FALSE (F, 0, no), not '", opt\$remove_outliers, "'.")
if (!output_format %in% c("se", "tsv", "csv"))
  abort("output_format must be se, tsv or csv (empty means se), not '", output_format_in, "'.")

# ── METAPROVIZ VERSION ──────────────────────────────────────────────────────
# outlier_detection() is part of MetaProViz from version 4.1.
if (!"outlier_detection" %in% getNamespaceExports("MetaProViz"))
  abort("This module needs MetaProViz >= 4.1 (exports outlier_detection()), found ",
        as.character(packageVersion("MetaProViz")), ".")

# ── LOAD INPUT ─────────────────────────────────────────────────────────────────
log_section("Loading input data")

# Two acceptable input shapes, mutually exclusive: se_rds (a SummarizedExperiment
# .rds), or all three of data_matrix, feature_matrix and sample_matrix (plain
# TSV/CSV, language-independent).
have_se  <- !is.null(se_path) && nzchar(se_path)
have_csv <- !is.null(data_matrix_path) && nzchar(data_matrix_path) &&
            !is.null(feature_matrix_path) && nzchar(feature_matrix_path) &&
            !is.null(sample_matrix_path) && nzchar(sample_matrix_path)
have_partial_csv <- !have_csv && (
  (!is.null(data_matrix_path) && nzchar(data_matrix_path)) ||
  (!is.null(feature_matrix_path) && nzchar(feature_matrix_path)) ||
  (!is.null(sample_matrix_path) && nzchar(sample_matrix_path))
)

if (have_se && have_csv)
  abort("Provide either se_rds, or all three of data_matrix, feature_matrix and ",
        "sample_matrix, not both.")
if (have_se && have_partial_csv)
  abort("se_rds was provided together with some of data_matrix, feature_matrix and ",
        "sample_matrix. Provide either se_rds alone, or all three of the matrices, not a mix.")
if (have_partial_csv)
  abort("data_matrix, feature_matrix and sample_matrix must all be ",
        "provided together.")
if (!have_se && !have_csv)
  abort("Provide either se_rds, or all three of data_matrix, feature_matrix and ",
        "sample_matrix.")

# how the report names the sample metadata, depending on how the input was given
samp_meta_txt <- if (have_se) {
  sprintf("sample metadata (<code>colData</code> of <code>%s</code>)", esc(basename(se_path)))
} else sprintf("sample metadata (<code>%s</code>)", esc(basename(sample_matrix_path)))

if (have_se) {
  if (!file.exists(se_path)) abort("SE file not found: ", se_path)
  se <- tryCatch(readRDS(se_path),
                 error = function(e) abort("Failed to read SE: ",
                                           conditionMessage(e)))
  if (!is(se, "SummarizedExperiment"))
    abort("Object in ", se_path, " is not a SummarizedExperiment.")
  log_msg("INFO", "Loaded SE from ", basename(se_path), ": ", nrow(se),
          " features × ", ncol(se), " samples.")
} else {
  for (p in c(data_matrix_path, feature_matrix_path, sample_matrix_path))
    if (!file.exists(p)) abort("Input file not found: ", p)

  # TSV or CSV, by the file extension.
  read_flat <- function(path) {
    sep <- if (grepl("\\\\.csv\$", path, ignore.case = TRUE)) "," else "\\t"
    tryCatch(read.delim(path, sep = sep, check.names = FALSE,
                        stringsAsFactors = FALSE),
             error = function(e) abort("Failed to read ", path, ": ",
                                       conditionMessage(e)))
  }

  dm <- read_flat(data_matrix_path)
  fm <- read_flat(feature_matrix_path)
  sm <- read_flat(sample_matrix_path)

  if (ncol(dm) < 2)
    abort("data_matrix must have a feature-ID column plus at least one ",
          "sample column.")

  # Build the SE from the three tables, matched by the IDs in their first column.
  feature_ids <- as.character(dm[[1]])
  assay_matrix <- as.matrix(dm[, -1, drop = FALSE])
  rownames(assay_matrix) <- feature_ids
  mode(assay_matrix) <- "numeric"

  sample_ids <- as.character(sm[[1]])
  col_data <- sm[, -1, drop = FALSE]
  rownames(col_data) <- sample_ids

  feature_ids2 <- as.character(fm[[1]])
  row_data <- fm[, -1, drop = FALSE]
  rownames(row_data) <- feature_ids2

  missing_samples <- setdiff(colnames(assay_matrix), sample_ids)
  if (length(missing_samples) > 0)
    abort("data_matrix has sample column(s) not present in ",
          "sample_matrix: ", paste(missing_samples, collapse = ", "))
  missing_features <- setdiff(rownames(assay_matrix), feature_ids2)
  if (length(missing_features) > 0)
    abort("data_matrix has feature(s) not present in feature_matrix: ",
          paste(head(missing_features, 5), collapse = ", "),
          if (length(missing_features) > 5) ", ..." else "")

  col_data <- col_data[colnames(assay_matrix), , drop = FALSE]
  row_data <- row_data[rownames(assay_matrix), , drop = FALSE]

  se <- SummarizedExperiment(assays = list(counts = assay_matrix),
                             colData = col_data, rowData = row_data)
  log_msg("INFO", "Built SE from data_matrix/feature_matrix/sample_matrix: ",
          nrow(se), " features × ", ncol(se), " samples.")
}

# Name of the input for the report.
source_label <- if (have_se) {
  basename(se_path)
} else {
  paste(basename(data_matrix_path), basename(feature_matrix_path),
        basename(sample_matrix_path), sep = " + ")
}

# ── OUTLIER DETECTION ────────────────────────────────────────────────────────
log_section("Running MetaProViz::outlier_detection()")

# outlier_detection() takes the samples in rows and the features in columns.
assay_df       <- t(assay(se, 1)) %>% as.data.frame(check.names = FALSE)
sample_info_df <- as.data.frame(colData(se), check.names = FALSE)
# MetaProViz adds its own column Outliers and fails if there is one already, for example in the output of an earlier run of
# this module. The old column is therefore not handed to it.
sample_info_df[["Outliers"]] <- NULL

# The conditions only color the plots, so a missing column is not fatal: all samples are one condition called "NA" then (in the
# copy handed to MetaProViz only). Samples with NA, an empty value or only whitespace are grouped under the same name, and a
# warning lists them. Numbers are turned into text.
has_biorep       <- biorep_col %in% colnames(sample_info_df)
has_conditions   <- conditions_col %in% colnames(sample_info_df)
no_condition_ids <- character(0)
if (!has_conditions) {
  log_msg("WARN", "Conditions column '", conditions_col, "' (--conditions_col) not found in colData. Continuing without ",
          "conditions: all samples are treated as one condition called 'NA'.")
  if (!nzchar(conditions_col)) conditions_col <- "Conditions"
  sample_info_df[[conditions_col]] <- "NA"
} else {
  cond_chr <- as.character(sample_info_df[[conditions_col]])
  no_cond  <- is.na(cond_chr) | trimws(cond_chr) == ""
  no_condition_ids <- rownames(sample_info_df)[no_cond]
  if (any(no_cond)) {
    cond_chr[no_cond] <- "NA"
    log_msg("WARN", length(no_condition_ids), " sample(s) have no value in the Conditions column '", conditions_col, "' (--conditions_col): ",
            paste(no_condition_ids, collapse = ", "), ". They are treated as the condition 'NA'.")
  }
  sample_info_df[[conditions_col]] <- cond_chr
}

# The conditions are required by MetaProViz, the biological replicates are optional (point shape of the second PCA plot).
metadata_info <- c(Conditions = conditions_col)
if (has_biorep) {
  metadata_info <- c(metadata_info, Biological_Replicates = biorep_col)
} else {
  log_msg("WARN", "Replicate column '", biorep_col, "' (--biorep_col) not found in colData. The PCA plot with the replicate ",
          "shapes is not made.")
}

# With very few samples the number of principal components cannot be chosen. That is no reason to stop the run.
too_few <- FALSE
out_res <- tryCatch(
  MetaProViz::outlier_detection(
    data                 = assay_df,
    metadata_sample      = sample_info_df,
    metadata_info        = metadata_info,
    core                 = FALSE,
    hotellins_confidence = hotellins_confidence
  ),
  error = function(e) {
    if (ncol(se) < 6 && (ncol(se) < 2 || grepl("principal components|5 numbers vector", conditionMessage(e)))) {
      too_few <<- TRUE
      return(NULL)
    }
    abort("outlier_detection() failed: ", conditionMessage(e))
  }
)

dfs   <- out_res[["DF"]];   if (is.null(dfs))   dfs   <- list()
plots <- out_res[["Plot"]]; if (is.null(plots)) plots <- list()
data_outliers <- dfs[["data_outliers"]]
if (too_few) {
  log_msg("WARN", "Only ", ncol(se), " sample(s), too few for the outlier test. All samples are kept without being tested.")
  data_outliers <- data.frame(Outliers = rep("not tested", ncol(se)), row.names = colnames(se))
}
if (is.null(data_outliers)) abort("outlier_detection() did not return DF\$data_outliers.")

# The replicate plot of MetaProViz has 9 point shapes. With more replicates, the ones after the ninth in the legend get no
# point, which the report points out.
n_rep <- if (has_biorep) length(unique(sample_info_df[[biorep_col]])) else 0
if (n_rep > 9)
  log_msg("WARN", "The replicate column '", biorep_col, "' (--biorep_col) has ", n_rep, " different values, and the replicate plot of MetaProViz has 9 point ",
          "shapes. Some of the replicates are not shown in that plot.")

# "no", "not tested", or Outlier_filtering_round_N with the round in which the sample was flagged.
outlier_status <- setNames(as.character(data_outliers[["Outliers"]]), rownames(data_outliers))
flagged <- names(outlier_status)[!outlier_status %in% c("no", "not tested")]
if (!too_few)
  log_msg("INFO", "Flagged ", length(flagged), " / ", ncol(se), " sample(s) as outliers: ",
          if (length(flagged) > 0) paste(flagged, collapse = ", ") else "(none)")

# The numbers of the rounds that ran.
rounds <- sort(as.integer(sub("^Hotellings_results_Round", "", grep("^Hotellings_results_Round", names(dfs), value = TRUE))))

# MetaProViz 5.1.0 reads the limit of a T2 plot only when the plot is drawn, and therefore every saved plot shows the limit of
# the last round. Each line layer still holds the limits of its own round, and the lines are set to them here, as in
# MetaProViz commit 746508c6 (not released yet). The title and the axis labels are replaced by shorter ones.
t2_limit <- function(p) {
  for (l in p\$layers) if ("UCL" %in% colnames(l\$data)) return(l\$data[["UCL"]][1])
  NA_real_
}
fix_t2_plot <- function(p, round) {
  ucl <- t2_limit(p)
  if (is.na(ucl)) return(p)
  for (l in p\$layers) {
    if (!"UCL" %in% colnames(l\$data)) next
    l\$mapping <- if ("linetype" %in% names(l\$mapping)) aes(yintercept = UCL, linetype = "UCL") else aes(yintercept = LCL)
  }
  suppressMessages(p + scale_y_continuous(
    breaks = function(lim) { b <- pretty(lim); sort(c(b[b >= 0 & abs(b - ucl) > 0.05 * diff(lim)], ucl)) },
    labels = function(x) as.character(round(x, 2))) +
    scale_linetype_discrete(name = NULL, labels = "T2_limit")) +
    labs(title = paste0("Hotelling's T2, round ", round), x = "Sample", y = "T2 value")
}
for (r in rounds) {
  nm <- paste0("HotellingsPlot_round", r)
  if (inherits(plots[[nm]], "ggplot")) plots[[nm]] <- fix_t2_plot(plots[[nm]], r)
}

# One entry per round: the samples tested, their T2 values, the components used and the limit.
round_info <- lapply(rounds, function(r) {
  res <- dfs[[paste0("Hotellings_results_Round", r)]]
  pcs <- dfs[[paste0("PCA_variance_Round", r)]]
  npcs <- pcs[["HotellingNPCs"]][1]
  p <- plots[[paste0("HotellingsPlot_round", r)]]
  list(round = r, samples = res[["Samples"]], t2 = setNames(res[[2]], res[["Samples"]]), npcs = npcs,
       explained = pcs[["CumulativeVarianceExplained"]][npcs], limit = if (inherits(p, "ggplot")) t2_limit(p) else NA_real_,
       flagged = names(outlier_status)[outlier_status == paste0("Outlier_filtering_round_", r)])
})
for (i in round_info)
  log_msg("INFO", "Round ", i\$round, ": ", length(i\$samples), " samples, ", i\$npcs, " principal component(s), T2 limit ",
          format(round(i\$limit, 2), nsmall = 2), ", flagged: ", if (length(i\$flagged) > 0) paste(i\$flagged, collapse = ", ") else "none")
# MetaProViz stops after 10 rounds, also if the last one still flags samples.
hit_round_limit <- length(round_info) == 10 && length(round_info[[10]]\$flagged) > 0
if (hit_round_limit)
  log_msg("WARN", "The outlier detection stopped after 10 rounds, and the last round still flagged samples.")

# The flagged samples with the round, the T2 value and the limit of that round, ordered by round.
flagged_df <- data.frame(Sample = flagged, Round = sub("^.*_round_", "", outlier_status[flagged]), stringsAsFactors = FALSE, row.names = NULL)

round_of <- match(as.integer(flagged_df\$Round), rounds)
flagged_df[["T2_value"]] <- vapply(seq_len(nrow(flagged_df)), function(k)
  round(round_info[[round_of[k]]]\$t2[[flagged_df\$Sample[k]]], 4), numeric(1))
flagged_df[["T2_limit"]] <- vapply(round_of, function(i) round(round_info[[i]]\$limit, 4), numeric(1))
flagged_df <- flagged_df[order(as.integer(flagged_df\$Round)), , drop = FALSE]

# ── BUILD OUTPUT SE ──────────────────────────────────────────────────────────
# The metabolite values are carried through unchanged. The Outliers column is added and the flagged samples are dropped
# unless --remove_outliers is FALSE.
se_outliers <- se
new_status <- unname(outlier_status[colnames(se_outliers)])
# An Outliers column of the input with other values is kept as Outliers_v1, the next time as Outliers_v2 and so on.
old_column_kept_as <- NULL
if ("Outliers" %in% colnames(colData(se_outliers)) && !identical(as.character(colData(se_outliers)\$Outliers), new_status)) {
  version <- 1L
  while (paste0("Outliers_v", version) %in% colnames(colData(se_outliers))) version <- version + 1L
  old_column_kept_as <- paste0("Outliers_v", version)
  colnames(colData(se_outliers))[colnames(colData(se_outliers)) == "Outliers"] <- old_column_kept_as
  log_msg("WARN", "The sample metadata already has a column 'Outliers'. It is now kept as '", old_column_kept_as, "'.")
}
colData(se_outliers)\$Outliers <- new_status

# If all samples are flagged, none is removed, since the output would be empty.
all_flagged <- length(flagged) > 0 && length(flagged) >= ncol(se_outliers)
if (remove_outliers && length(flagged) > 0) {
  if (all_flagged) {
    log_msg("WARN", "Outlier detection flagged all samples. All samples are kept in the output, since nothing would be left.")
  } else {
    log_msg("INFO", "Removing ", length(flagged), " flagged sample(s) from the output data.")
    se_outliers <- se_outliers[, setdiff(colnames(se_outliers), flagged), drop = FALSE]
  }
} else if (!remove_outliers) {
  log_msg("INFO", "--remove_outliers FALSE, the flagged samples are kept and only marked.")
}

# Metabolites that are excluded from the PCA because of zero variance. MetaProViz pre-fills this table with a placeholder
# row (Filtering round 1, Metabolite 2) that stays if nothing was excluded, so only rows with a real feature name are kept.
zero_var_df <- dfs[["Zero_variance_metabolites_core"]]
if (!is.null(zero_var_df) && "Metabolite" %in% colnames(zero_var_df)) {
  zero_var_df <- zero_var_df[as.character(zero_var_df[["Metabolite"]]) %in% colnames(assay_df), , drop = FALSE]
} else {
  zero_var_df <- data.frame(`Filtering round` = character(0), Metabolite = character(0), check.names = FALSE)
}

# For each excluded metabolite: the value that all samples of that round have (NA counts as 0).
zero_var_case  <- character(0)
zero_var_value <- character(0)
if (nrow(zero_var_df) > 0) {
  # The samples left in round r are all samples except those flagged in an earlier round.
  flag_round <- setNames(suppressWarnings(as.integer(flagged_df\$Round)), flagged_df\$Sample)
  zv <- lapply(seq_len(nrow(zero_var_df)), function(i) {
    r <- suppressWarnings(as.integer(zero_var_df[["Filtering round"]][i]))
    if (is.na(r)) r <- 1L
    earlier <- !is.na(flag_round) & flag_round < r
    v <- assay_df[setdiff(rownames(assay_df), names(flag_round)[earlier]), as.character(zero_var_df[["Metabolite"]][i])]
    if (all(is.na(v) | v == 0)) c("not_detected", "0") else c("same_value", format(v[!is.na(v)][1], trim = TRUE))
  })
  zero_var_case  <- vapply(zv, `[`, character(1), 1)
  zero_var_value <- vapply(zv, `[`, character(1), 2)
}
zero_var_df[["Value"]] <- zero_var_value
zv_not_detected <- as.character(zero_var_df[["Metabolite"]])[zero_var_case == "not_detected"]
zv_same_value   <- as.character(zero_var_df[["Metabolite"]])[zero_var_case == "same_value"]
if (length(zv_not_detected) > 0)
  log_msg("WARN", length(zv_not_detected), " metabolite(s) excluded from the PCA with 0 or NA in all samples of the round: ",
          paste(zv_not_detected, collapse = ", "), ".")
if (length(zv_same_value) > 0)
  log_msg("WARN", length(zv_same_value), " metabolite(s) excluded from the PCA with the same value in all samples of the round: ",
          paste0(zv_same_value, " (", zero_var_value[zero_var_case == "same_value"], ")", collapse = ", "), ".")

# ── WRITE OUTPUTS ─────────────────────────────────────────────────────────────
log_section("Writing outputs")
# SE as RDS, or the three matrices as TSV/CSV (only the first assay)
write_out <- function(x, files) {
  if (output_format == "se") return(saveRDS(x, files))
  flat <- function(d) {
    d <- as.data.frame(d, check.names = FALSE, stringsAsFactors = FALSE)
    d[] <- lapply(d, function(col) if (is.list(col)) vapply(col, paste, character(1), collapse = "; ") else col)
    d
  }
  sep <- if (output_format == "csv") "," else "\\t"
  for (i in 1:3) {
    tab <- switch(i,
      data.frame(Feature = rownames(x), flat(assay(x, 1)), check.names = FALSE),
      data.frame(Feature = rownames(x), flat(rowData(x)), check.names = FALSE),
      data.frame(Sample = colnames(x), flat(colData(x)), check.names = FALSE))
    write.table(tab, files[i], sep = sep, quote = output_format == "csv", row.names = FALSE, na = "NA")
  }
}
if (output_format != "se" && length(assays(se_outliers)) > 1)
  log_msg("WARN", "The input has ", length(assays(se_outliers)), " assays. Only the first one is written to the data matrix.")
write_out(se_outliers, se_out);                     log_msg("INFO", "Written: ", paste(se_out, collapse = ", "))
write.table(flagged_df, outliers_out, sep = "\\t", quote = FALSE, row.names = FALSE)
# Column names without spaces, as in the report table.
zero_var_file_df <- setNames(zero_var_df, gsub(" ", "_", colnames(zero_var_df)))
write.table(zero_var_file_df, zerovar_out, sep = "\\t", quote = FALSE, row.names = FALSE)
saveRDS(plots, plots_out)
log_msg("INFO", "Written: ", paste(c(outliers_out, zerovar_out, plots_out), collapse = ", "))

# ── HTML REPORT ────────────────────────────────────────────────────────────
log_section("Building report")

# HTML table of a data frame, in a box that scrolls when it is long.
build_table_html <- function(df) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  header <- paste0("<th>", esc(colnames(df)), "</th>", collapse = "")
  rows <- apply(df, 1, function(r)
    paste0("<tr>", paste0("<td>", esc(as.character(r)), "</td>", collapse = ""), "</tr>"))
  paste0('<div class="scroll-table"><table><thead><tr>', header,
         '</tr></thead><tbody>', paste(rows, collapse = ""), '</tbody></table></div>')
}
# The names inside a gray box, under its label: all of them, one per row in a scrollable list.
names_html <- function(x) paste0("</p><div class=\"scroll-names\">",
  paste0("<div><code>", esc(x), "</code></div>", collapse = ""), "</div>")
graybox <- function(...) paste0('<div class="graybox">', paste0(...), "</div>")
# pl(): singular or plural. sel(): a parameter with its value, and the default if it was changed.
pl <- function(n, one, many) if (n == 1) one else many
sel <- function(param, value, default) {
  paste0("<code>", param, " ", esc(value), "</code> ",
         if (identical(as.character(value), as.character(default))) "(default)"
         else paste0("(default: ", esc(default), ")"))
}

# Gray box under the conditions column: no such column, or samples without a condition. The two boxes are about the PCA
# plots and are left out if the test did not run.
group_values <- unique(sample_info_df[[conditions_col]])
cond_box_html <- if (too_few) "" else if (!has_conditions) graybox(
  "<p><strong>There is no such column in the sample metadata, and therefore all samples are treated as one condition called 'NA'.</strong></p>") else
  if (length(no_condition_ids) > 0) graybox(
    if (length(no_condition_ids) == ncol(se))
      "<p><strong>No sample has a value in the Conditions column.</strong> All samples are treated as one condition called 'NA'.</p>" else paste0(
      "<p><strong>", length(no_condition_ids), " sample", pl(length(no_condition_ids), " has", "s have"),
      " no value in the Conditions column:</strong>", names_html(no_condition_ids), "<p>",
      pl(length(no_condition_ids), "This sample is", "These samples are"), " treated as one condition called 'NA'.</p>")) else ""
params_html <- paste0(
  "<ul>",
  "<li><p>", sel("--conditions_col", conditions_col, "Conditions"),
  ": the column of the ", samp_meta_txt, " that holds the conditions. The PCA plots are colored by them.</p>", cond_box_html, "</li>",
  "<li><p>", sel("--biorep_col", biorep_col, "Biological_Replicates"),
  ": the column of the ", samp_meta_txt, " that holds the biological replicates. It sets the point shapes in one of the PCA plots.</p>",
  if (!has_biorep && !too_few) graybox(
    "<p><strong>There is no such column in the sample metadata, and therefore the PCA plot with the replicate shapes is not shown.</strong></p>") else "",
  "</li>",
  "<li><p>", sel("--hotellins_confidence", format(hotellins_confidence), "0.99"),
  ": the confidence level of the Hotelling's T2 test, between 0 and 1. With a higher value, fewer samples are flagged.</p></li>",
  "<li><p>", sel("--remove_outliers", if (remove_outliers) "TRUE" else "FALSE", "TRUE"), ": ",
  if (remove_outliers) "the flagged samples are removed from the output data." else
    "the flagged samples are kept in the output data and only marked in the column <code>Outliers</code> of the sample metadata.",
  "</p>",
  if (all_flagged && remove_outliers) graybox(
    "<p><strong>All samples were flagged, and therefore none was removed.</strong></p>") else "",
  "</li>",
  "</ul>")

# The flagged samples in a table that scrolls when it is long.
flagged_html <- if (length(flagged) > 0) {
  tbl <- flagged_df
  for (col in c("T2_value", "T2_limit")) tbl[[col]] <- sprintf("%.2f", tbl[[col]])
  paste0(graybox("<p><strong>", length(flagged), " of ", ncol(se), " samples ", pl(length(flagged), "was", "were"), " flagged as ",
                 pl(length(flagged), "an outlier", "outliers"), ".</strong></p>"),
    "<p>Below, each flagged sample (<code>Sample</code>) is listed with the round in which it was flagged (<code>Round</code>), ",
    "its T2 value in that round (<code>T2_value</code>) and the limit of that round (<code>T2_limit</code>). The table is saved ",
    "as <code>", esc(outliers_out), "</code>.</p>", build_table_html(tbl),
    "<p>A flagged sample does not necessarily have to be treated as an outlier. There can be other reasons for its ",
    "difference, for example real biology or a batch effect. The plots below help to decide whether it should stay in the ",
    "data.</p>")
} else if (too_few) {
  graybox("<p><strong>There are too few samples for the outlier test.</strong> ",
          if (ncol(se) == 1) "The sample is kept without being tested." else paste0("All ", ncol(se), " samples are kept without being tested."),
          "</p>")
} else graybox("<p><strong>None, no samples were flagged as outliers.</strong></p>")

if (!is.null(old_column_kept_as))
  flagged_html <- paste0(flagged_html, graybox(
    "<p><strong>The input already has a column <code>Outliers</code>.</strong> It is now kept as <code>", esc(old_column_kept_as),
    "</code>.</p>"))

# The detection rounds: a table, and the T2 plot of each round. Only round 1 is open, the later ones are folded in.
round_tbl <- if (length(round_info) > 0) do.call(rbind, lapply(round_info, function(i) data.frame(
  Round = i\$round, Samples = length(i\$samples), PCs = i\$npcs, Variance_explained = paste0(round(100 * i\$explained), "%"),
  T2_limit = format(round(i\$limit, 2), nsmall = 2), Flagged = length(i\$flagged)))) else NULL
t2_img <- function(r) {
  p <- plots[[paste0("HotellingsPlot_round", r)]]
  if (!inherits(p, "ggplot")) return("")
  src <- tryCatch(png_to_b64(p, h = 4.5), error = function(e) {
    log_msg("WARN", "Could not render the T2 plot of round ", r, ": ", conditionMessage(e)); NA_character_ })
  if (is.na(src)) "" else sprintf('<img src="%s" alt="T2 plot of round %d" />\n', src, r)
}
later <- rounds[-1]
rounds_html <- paste0(
  "<p>Each round runs a PCA on the samples that are left, which sums up the variance between them in principal components (PC). ",
  "PC1 explains the largest share of this variance, PC2 the second largest, and further PCs less and less. The test is run on ",
  "the first PCs only. Their number is chosen automatically in each round, at the point where further PCs add little variance.</p>",
  "<p>The table lists for each round the number of samples tested (<code>Samples</code>), the number of PCs used ",
  "(<code>PCs</code>), how much of the variance they explain (<code>Variance_explained</code>), the limit (<code>T2_limit</code>) ",
  "and the number of samples above it (<code>Flagged</code>). The limit is the highest T2 value a sample can have without being ",
  "flagged, and it is calculated anew in each round.</p>", build_table_html(round_tbl),
  if (hit_round_limit) graybox("<p><strong>The detection stopped after 10 rounds, and the last round still flagged samples.</strong></p>") else "",
  "<p>The T2 plots show the T2 value of every sample. Samples above the red line, the <code>T2_limit</code> of the round, are ",
  "shown in red.</p>",
  if (length(rounds) > 0) t2_img(rounds[1]) else "",
  if (length(later) > 0) paste0("<details><summary>T2 plots of the later rounds (", length(later), ")</summary>",
    paste0(vapply(later, t2_img, character(1)), collapse = ""), "</details>") else "")

zero_var_tbl  <- build_table_html(setNames(zero_var_df, gsub(" ", "_", colnames(zero_var_df))))
# A note under the table for the value 0, the only case with a clear cause.
zero_var_html <- if (!is.null(zero_var_tbl)) paste0(zero_var_tbl,
  if (length(zv_not_detected) > 0) paste0(
    "<p>A value of 0 means that the metabolite was not detected in any tested sample. Metabolites that were never detected ",
    "should be removed beforehand, see the <code>metaproviz/processingfilter</code> and <code>metaproviz/processingimpute</code> ",
    "modules.</p>") else "") else
  graybox("<p><strong>None, no metabolites were excluded for zero variance.</strong></p>")

# Why a metabolite is excluded. The column and file notes are only shown if a metabolite was excluded.
zero_var_intro_html <- paste0("<p>The PCA divides each metabolite by the spread of its values. A metabolite with the same value ",
  "in all tested samples has a spread of 0. Since dividing by 0 is not possible, such a metabolite is left out of the PCA in ",
  "that round. It stays in the output data.",
  if (nrow(zero_var_df) > 0) paste0(" NA values count as 0.</p><p>The table below shows the excluded metabolites (<code>Metabolite</code>), ",
    "the round in which each was excluded (<code>Filtering_round</code>) and the value that all tested samples have for it ",
    "(<code>Value</code>). The table is saved as <code>", esc(zerovar_out), "</code>.") else "", "</p>")

# The two PCA plots of all samples. The PCA and scree plots of the single rounds are only saved in the plots RDS.
summary_plot_titles <- c(
  QC_PCA_and_Outliers = "PCA of all samples, colored by condition, outlier status shape",
  QC_PCA_Replicates   = "PCA of all samples, colored by condition, replicate shape"
)
# The texts are HTML, so the value "no" can be shown in code style.
summary_plot_text <- c(
  QC_PCA_and_Outliers = paste0(
    "The shape marks the round in which a sample was flagged, or <code>no</code> for a sample that was not flagged. A flagged ",
    "sample does not have to lie apart from its condition here, since the test can use more PCs than the two in this plot."),
  QC_PCA_Replicates = paste0(
    "The shape marks the biological replicate. The replicates of a condition are expected to sit close together. A replicate ",
    "far from the others can point to a technical problem with that sample, or to a larger biological variability.")
)
plot_html <- ""
for (nm in names(summary_plot_titles)) {
  p <- plots[[nm]]
  if (is.null(p) || !inherits(p, "ggplot")) next
  title <- summary_plot_titles[[nm]]
  src <- tryCatch(png_to_b64(p),
                  error = function(e) {
                    log_msg("WARN", "Could not render plot '", nm, "': ", conditionMessage(e)); NA_character_
                  })
  if (!is.na(src)) {
    plot_html <- paste0(plot_html,
      sprintf('<h3>%s</h3>\n<p>%s</p>\n<img src="%s" alt="%s" />\n', esc(title), summary_plot_text[[nm]], src, esc(title)),
      if (nm == "QC_PCA_Replicates" && n_rep > 9) graybox(
        "<p><strong>The plot can only show 9 different point shapes, and since there are more replicates than that, some of them are not shown.</strong></p>") else "")
  }
}
n_plots <- sum(vapply(names(summary_plot_titles), function(nm) inherits(plots[[nm]], "ggplot"), logical(1)))
# There is no such plot if no sample was flagged and there is no replicate column. The PCA of round 1 is shown then.
if (n_plots == 0 && inherits(plots[["PCA_round1"]], "ggplot")) {
  src <- tryCatch(png_to_b64(plots[["PCA_round1"]]), error = function(e) {
    log_msg("WARN", "Could not render plot 'PCA_round1': ", conditionMessage(e)); NA_character_ })
  if (!is.na(src)) plot_html <- sprintf(
    '<h3>%s</h3>\n<img src="%s" alt="%s" />\n', "PCA of round 1, colored by condition", src,
    "PCA of round 1, colored by condition")
}
# How to read the PCA plots. The PCA and scree plot of every round are only stored in the plots RDS.
plots_intro_html <- paste0("<p>",
  switch(as.character(n_plots), "2" = "Both plots show", "1" = "The plot shows", "The plot of round 1 shows"),
  " all samples, with PC1 on the horizontal axis and PC2 on the vertical axis. The percentage on each axis is the share of ",
  "the variance that this PC explains. ",
  if (length(flagged) > 0 && n_plots > 0)
    paste0("Flagged samples are included", if (nrow(zero_var_df) > 0) ", and excluded metabolites are not used. " else ". ")
  else if (nrow(zero_var_df) > 0) "Excluded metabolites are not used. " else "",
  "Each point is one sample, and samples with ",
  "similar metabolite values lie close together. ",
  if (length(group_values) > 1) "Samples of one condition are expected to form a cluster. " else "",
  "The PCA and scree plot of each round are stored in <code>", esc(plots_out), "</code>.</p>")

# The sample count of the output, with the flagged samples that were removed before it.
n_removed <- ncol(se) - ncol(se_outliers)
samples_txt <- paste0(ncol(se_outliers), " sample", pl(ncol(se_outliers), "", "s"),
  if (n_removed > 0) paste0(" after ", n_removed, " flagged sample", pl(n_removed, " was", "s were"), " removed") else "")
run_meta_html <- sprintf(
'<dl>
   <dt>Input</dt><dd>%s</dd>
   <dt>n features</dt><dd>%d</dd>
   <dt>n samples</dt><dd>%s</dd>
   <dt>Outliers flagged</dt><dd>%s</dd>
 </dl>',
 esc(source_label), nrow(se), samples_txt, if (too_few) "not tested" else length(flagged))

# The sections about the rounds, the PCA and the excluded metabolites are left out if the test did not run.
detail_html <- if (too_few) "" else paste0(
  "<h2>Detection rounds</h2>\\n", rounds_html,
  "\\n\\n<h2>PCA plots</h2>\\n", plots_intro_html, "\\n", plot_html,
  "\\n\\n<h2>Metabolites excluded (zero variance)</h2>\\n", zero_var_intro_html, "\\n", zero_var_html)

# ── SESSION SUMMARY (packages used + citation reminder) ─────────────────────
session_info_text <- paste(capture.output(sessionInfo()), collapse = "\\n")
session_summary_html <- sprintf(
'<details>
  <summary>Full R session info (click to expand)</summary>
  <pre>%s</pre>
</details>
<p>Please cite MetaProViz, base R and the dependencies listed here and in the Citations section
if you use results or plots from this report.</p>',
esc(session_info_text))

html <- sprintf('<!DOCTYPE html><html><head><meta charset="utf-8">
<title>Processing: Outlier Detection Report</title>
<style>
  body{font-family:Arial,sans-serif;max-width:980px;margin:2em auto;padding:0 1em;line-height:1.5}
  h1{color:#1F3A5F;border-bottom:2px solid #1F3A5F;padding-bottom:.3em}
  h2{color:#1F3A5F;margin-top:2em}
  h3{color:#345;margin-top:1.4em}
  dl{display:grid;grid-template-columns:max-content 1fr;gap:.3em 1em}
  dt{font-weight:bold;color:#345}
  img{max-width:100%%;border:1px solid #ddd;padding:4px;background:#fff;margin:.4em 0 1.2em}
  code{background:#f2f2f2;padding:.15em .35em;border-radius:3px}
  li{margin:.25em 0}
  .graybox{background:#f2f2f2;border-left:4px solid #999;padding:.1em 1em;margin:1em 0;border-radius:3px}
  .graybox code{background:#e0e0e0}
  .scroll-names{max-height:160px;overflow-y:auto;line-height:1.9;margin-bottom:.4em}
  details summary{cursor:pointer;margin:.6em 0}
  table{border-collapse:collapse;width:100%%;font-size:.9em}
  th,td{border:1px solid #ccc;padding:.35em .6em;text-align:left}
  th{background:#f0f4f8}
  .scroll-table{max-height:320px;overflow-y:auto;border:1px solid #cbd6e4;border-radius:6px;margin:.4em 0}
  .scroll-table table{border:0;margin:0}
  .scroll-table thead th{position:sticky;top:0;background:#f0f4f8;z-index:1}
</style></head><body>
<h1>Processing: Outlier Detection</h1>
<p><em>Generated by the METAPROVIZ_PROCESSINGOUTLIERS module.</em></p>

<h2>Run summary</h2>%s

<h2>Citations</h2>
<p>
If you use results or plots from this analysis in a publication, please cite:
</p>
<ul>
  <li><strong>MetaProViz:</strong>
  <a href="https://doi.org/10.1038/s44320-026-00231-8">Schmidt et al., Integrated metabolomics data analysis to generate mechanistic hypotheses with MetaProViz, Molecular Systems Biology 2026.</a></li>
  <li><strong>Dependencies:</strong>
  <a href="https://doi.org/10.32614/R.manuals">R Core Team, R: A Language and Environment for Statistical Computing, R Foundation for Statistical Computing</a>, <a href="https://doi.org/10.18129/B9.bioc.SummarizedExperiment">Morgan et al., SummarizedExperiment: A container (S4 class) for matrix-like assays, Bioconductor</a>, <a href="https://doi.org/10.1038/nmeth.3252">Huber et al., Orchestrating high-throughput genomic analysis with Bioconductor, Nature Methods 2015</a>, <a href="https://doi.org/10.1007/978-3-319-24277-4">Wickham, ggplot2: Elegant Graphics for Data Analysis, Springer-Verlag New York 2016</a>, <a href="https://doi.org/10.32614/CRAN.package.factoextra">Kassambara and Mundt, factoextra: Extract and Visualize the Results of Multivariate Data Analyses, CRAN</a>, <a href="https://doi.org/10.32614/RJ-2016-060">Tang et al., ggfortify: Unified Interface to Visualize Statistical Results of Popular R Packages, The R Journal 2016</a>, <a href="https://doi.org/10.32614/CRAN.package.ggrepel">Slowikowski, ggrepel: Automatically Position Non-Overlapping Text Labels with ggplot2, CRAN</a> and <a href="https://doi.org/10.32614/CRAN.package.inflection">Christopoulos, inflection: Finds the Inflection Point of a Curve, CRAN</a>.
  The other R packages used are listed with their versions in the session summary at the end of this report.</li>
  <li><strong>Outlier detection method:</strong>
  <a href="https://doi.org/10.1214/aoms/1177732979">Hotelling, The Generalization of Student&#39;s Ratio, The Annals of Mathematical Statistics 1931</a> and
  <a href="https://doi.org/10.1080/00224065.1992.12015232">Tracy et al., Multivariate Control Charts for Individual Observations, Journal of Quality Technology 1992</a>.</li>
  <li><strong>This module:</strong> <code>metaproviz/processingoutliers</code>, an nf-core module. It has no publication of its own and is cited through the nf-core publication below. In the methods, name the module.</li>
  <li><strong>nf-core:</strong> <a href="https://doi.org/10.1038/s41587-020-0439-x">Ewels et al., The nf-core framework for community-curated bioinformatics pipelines, Nature Biotechnology 2020.</a></li>
  <li><strong>Nextflow:</strong> <a href="https://doi.org/10.1038/nbt.3820">Di Tommaso et al., Nextflow enables reproducible computational workflows, Nature Biotechnology 2017.</a></li>
</ul>

<h2>Description</h2>
<p>
This is the final module in the processing chain (<code>processingfilter</code>, <code>processingimpute</code>,
<code>processingnormalize</code> and <code>processingoutliers</code>). The input data should contain no pool or QC samples
and should already be filtered, imputed and normalized.
</p>
<p>
This module uses
<a href="https://saezlab.github.io/MetaProViz/reference/outlier_detection.html"><code>MetaProViz::outlier_detection()</code></a>
to find outlier samples. The detection is based on a principal component analysis (PCA) followed by Hotelling&#39;s T2 test
(Hotelling, 1931, Tracy et al., 1992). Each sample gets a T2 value from the test. The higher this value, the more the sample
differs from the average of all tested samples. A sample is flagged as an outlier if its value is above a limit. Flagged samples are then
left out, and the detection is repeated until no further sample is flagged, at most 10 times.
</p>
<p>
Metabolites with the same value in every sample are left out of the PCA. The
output data keeps all metabolites with their original values, and by default the flagged samples are removed from it.
</p>
<p><strong>The parameters selected for this run:</strong></p>
%s

<h2>Flagged samples</h2>
%s

%s

<h2>Run notes (log)</h2>
<p>A separate file, <code>%s</code>, records every step of this run,
including any warnings. Check it first if a result here looks unexpected.</p>

<h2>Session summary</h2>
<p>Full R session used to generate this report — every package, and its version:</p>
%s

</body></html>',
run_meta_html, params_html, flagged_html, detail_html,
esc(log_out), session_summary_html)

writeLines(html, report_out)
log_msg("INFO", "Written: ", report_out)

# MetaProViz and OmnipathR write their own log files and plot dumps (one Rplots PDF per PCA round) to the working
# directory. They are no outputs of this module and are deleted here, at the very end.
unlink("metaproviz-log", recursive = TRUE)
unlink("omnipathr-log", recursive = TRUE)
unlink(Sys.glob("Rplots*.pdf"))

flush_log()
message(sprintf(
  "\\n✓ processingoutliers complete | %s | %d warning(s) | %d error(s)",
  if (too_few) "not tested" else paste(length(flagged), "/", ncol(se), "sample(s) flagged"), warn_count, err_count))
