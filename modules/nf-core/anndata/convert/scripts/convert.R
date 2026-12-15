#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
h5ad <- args[1]
prefix <- args[2]

# load libraries
library(anndataR)
library(SeuratObject)
library(SingleCellExperiment)

# read input
adata <- read_h5ad(h5ad)

# convert to Seurat
obj <- adata$as_Seurat()

# save files
saveRDS(obj, file = paste0(prefix, ".seurat.rds"))

# convert to SingleCellExperiment
obj <- adata$as_SingleCellExperiment()

# save files
saveRDS(obj, file = paste0(prefix, ".sce.rds"))
