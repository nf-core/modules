#!/usr/bin/env Rscript

# Differential RNA-editing test across sample groups, using bullseyeR's
# beta-binomial (or binomial / quasibinomial) GLM:
# https://github.com/mflamand/bullseyeR (MIT License, Copyright (c) 2026 mflamand).
# bullseyeR is not yet on conda/bioconda or CRAN -- see this module's Dockerfile.

# bullseye() forks `cores` worker processes internally; without capping each
# worker's own BLAS/OpenMP thread pool to 1, N worker processes x M threads
# oversubscribes the node's process limit and every model fit silently fails
# (fit_status "fit_failed" for every site, no error raised). This must run
# BEFORE any library() call: OpenBLAS/OpenMP/data.table can all lazily spin up
# their thread pools as a side effect of package loading, reading these env
# vars once at that point -- setting them afterward is a race that only
# sometimes wins, producing non-reproducible fit results between runs.
Sys.setenv(
    OPENBLAS_NUM_THREADS    = "1",
    OMP_NUM_THREADS         = "1",
    MKL_NUM_THREADS         = "1",
    BLIS_NUM_THREADS        = "1",
    VECLIB_MAXIMUM_THREADS  = "1",
    NUMEXPR_NUM_THREADS     = "1"
)

suppressPackageStartupMessages({
    library(data.table)
    library(bullseyeR)
    library(nfcore.utils)
})

setDTthreads(1)
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1)
    RhpcBLASctl::omp_set_num_threads(1)
}

# bullseye() parallelises per-site fitting over `cores` forked workers
# (parallel::mclapply); L'Ecuyer-CMRG + a fixed seed makes each worker's RNG
# substream deterministic across runs, otherwise optimizer starting points
# depend on ambient time/PID-seeded RNG state and fit_status/coefficients can
# differ between two runs of the exact same inputs.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)

# bullseye()'s test_coefficients/contrasts/betabin_control/dataset/filter.col
# arguments take vectors, named lists or data frames, which process_inputs()'s
# single-value `--key value` CLI scheme can't express -- not exposed here.
# Every non-intercept design coefficient is tested, bullseye()'s own default.
opt <- list(
    prefix          = "${prefix}",
    coverage        = "${coverage}",
    mutations       = "${mutations}",
    samplesheet     = "${samplesheet}",
    sample_column   = "sample",
    reference_level = NULL,
    design          = "~condition",
    group_var       = NULL,
    min_cov         = 10,
    min_edit        = 0.05,
    link            = "betabin",
    filter_sites    = NULL,
    prefilter       = FALSE,
    min_replicates  = 2,
    diagnostics     = FALSE,
    all_values      = FALSE,
    cores           = "${task.cpus}"
)

opt <- process_inputs(
    opt,
    args             = "${args}",
    keys_to_nullify  = c("reference_level", "group_var", "filter_sites"),
    expected_files   = c("coverage", "mutations", "samplesheet"),
    expected_double  = c("min_edit"),
    expected_integer = c("min_cov", "min_replicates", "cores"),
    expected_boolean = c("prefilter", "diagnostics", "all_values"),
    required_opts    = c("coverage", "mutations", "samplesheet")
)

#######################################################################
## Inputs                                                            ##
#######################################################################

cov <- fread(opt[["coverage"]])
mut <- fread(opt[["mutations"]])
observations <- as.data.frame(fread(opt[["samplesheet"]]))
design <- as.formula(opt[["design"]])
group_col <- if (!is.null(opt[["group_var"]])) opt[["group_var"]] else all.vars(design)[1]

if (!opt[["sample_column"]] %in% colnames(observations)) {
    stop(sprintf("samplesheet must contain the sample column '%s'", opt[["sample_column"]]))
}
if (!group_col %in% colnames(observations)) {
    stop(sprintf("samplesheet must contain the design column '%s'", group_col))
}

site_cols <- c("#chr", "start", "end", "strand")
if (!all(site_cols %in% colnames(cov)) || !identical(colnames(cov), colnames(mut))) {
    stop("coverage and mutation matrices must have identical columns, including ",
         paste(site_cols, collapse = ", "), ", plus one column per sample")
}
site_id <- paste(cov[["#chr"]], cov[["start"]], cov[["end"]], cov[["strand"]], sep = "_")
if (!identical(site_id, paste(mut[["#chr"]], mut[["start"]], mut[["end"]], mut[["strand"]], sep = "_"))) {
    stop("coverage and mutation matrices must list the same sites in the same order")
}

samples <- as.character(observations[[opt[["sample_column"]]]])
missing_samples <- setdiff(samples, colnames(cov))
if (length(missing_samples) > 0) {
    stop("samplesheet samples not found in the matrix columns: ", paste(missing_samples, collapse = ", "))
}

groups <- as.character(observations[[group_col]])
if (length(unique(groups)) < 2) {
    stop(sprintf("design column '%s' needs at least 2 groups, found: %s",
                 group_col, paste(unique(groups), collapse = ", ")))
}
if (!is.null(opt[["reference_level"]]) && !opt[["reference_level"]] %in% groups) {
    stop(sprintf("reference_level '%s' not found in design column '%s' (levels: %s)",
                 opt[["reference_level"]], group_col, paste(unique(groups), collapse = ", ")))
}

#######################################################################
## Run                                                               ##
#######################################################################

outfile <- paste0(opt[["prefix"]], ".glm.tsv")

if (nrow(cov) == 0) {
    warning("coverage/mutation matrices contain no sites; writing an empty result")
    fwrite(data.table(site = character()), file = outfile, sep = "\t")
} else {
    # colData's row names identify samples to bullseye(); rownames<- is dropped
    # by data.table, hence the as.data.frame() conversions.
    data_cov <- as.data.frame(cov)[, samples, drop = FALSE]
    data_mut <- as.data.frame(mut)[, samples, drop = FALSE]
    rownames(data_cov) <- site_id
    rownames(data_mut) <- site_id
    col_data <- observations[, setdiff(colnames(observations), opt[["sample_column"]]), drop = FALSE]
    rownames(col_data) <- samples
    # bullseye() always compares every level against the first one.
    if (!is.null(opt[["reference_level"]])) {
        col_data[[group_col]] <- relevel(factor(col_data[[group_col]]), ref = opt[["reference_level"]])
    }

    result <- bullseye(
        data_cov       = data_cov,
        data_mut       = data_mut,
        colData        = col_data,
        design         = design,
        group_var      = group_col,
        min            = opt[["min_edit"]],
        min.cov        = opt[["min_cov"]],
        link           = opt[["link"]],
        numCores       = opt[["cores"]],
        filter.sites   = opt[["filter_sites"]],
        prefilter      = opt[["prefilter"]],
        min_replicates = opt[["min_replicates"]],
        diagnostics    = opt[["diagnostics"]],
        all_values     = opt[["all_values"]],
        verbose        = FALSE
    )
    fwrite(as.data.table(result), file = outfile, sep = "\t")
}

process_end(
    packages = list(
        "r-aod"     = "aod",
        "bullseyer" = "bullseyeR"
    ),
    task_name     = "${task.process}",
    versions_path = "versions.yml",
    log_path      = paste0(opt[["prefix"]], ".R_sessionInfo.log")
)
