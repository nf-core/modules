#!/usr/bin/env Rscript

library(scds)
library(SingleCellExperiment)

cli_args <- commandArgs(trailingOnly = TRUE)

set.seed(0)

sce <- readRDS(cli_args[1])

# Annotate doublet using binary classification based doublet scoring:
sce <- bcds(sce, retRes = TRUE, estNdbl=TRUE)

# Annotate doublet using co-expression based doublet scoring:
try({
    sce <- cxds(sce, retRes = TRUE, estNdbl=TRUE)
})

# If cxds worked, run hybrid, otherwise use bcds annotations
if ("cxds_score" %in% colnames(colData(sce))) {
    # Combine both annotations into a hybrid annotation
    sce <- cxds_bcds_hybrid(sce, estNdbl=TRUE)

    predictions <- colData(sce)[, 'hybrid_call', drop=FALSE]
} else {
    predictions <- colData(sce)[, 'bcds_call', drop=FALSE]
}

saveRDS(sce, paste0(cli_args[2], ".rds"))

colnames(predictions) <- cli_args[2]
write.csv(predictions, paste0(cli_args[2], ".csv"))

