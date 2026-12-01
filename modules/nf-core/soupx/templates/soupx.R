#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(anndataR)
    library(Seurat)
    library(Matrix)
    library(SoupX)
})

set.seed(0)

h5ad_filtered <- "${h5ad_filtered}"
h5ad_raw      <- "${h5ad_raw}"
prefix        <- "${prefix}"
npcs              <- as.integer(${npcs})
cluster_algorithm <- as.integer(${cluster_algorithm})
valid_algorithms  <- c(1L, 2L, 3L, 4L)
if (!cluster_algorithm %in% valid_algorithms) {
    stop(paste0(
        "Invalid cluster_algorithm ", cluster_algorithm,
        ". Must be one of: 1 (louvain), 2 (louvain_multilevel), 3 (slm), 4 (leiden)."
    ))
}

arguments <- scan(text = ${arguments}, what = character(), quiet = TRUE)
options <- list("--input-layer" = "X", "--output-layer" = "ambient", "--cluster-resolution" = "0.8")
if (length(arguments) %% 2L != 0L) stop("SoupX options must be flag and value pairs")
for (index in seq_len(length(arguments) / 2L)) {
    flag <- arguments[2L * index - 1L]
    if (!flag %in% names(options)) stop(paste("Unknown option:", flag))
    options[[flag]] <- arguments[2L * index]
}
input_layer <- options[["--input-layer"]]
output_layer <- options[["--output-layer"]]
resolution <- as.numeric(options[["--cluster-resolution"]])
if (!is.finite(resolution) || resolution <= 0) stop("Clustering resolution must be positive")

adata     <- read_h5ad(h5ad_filtered)
adata_raw <- read_h5ad(h5ad_raw)

# anndata stores cells x genes; Seurat/SoupX expect genes x cells
if (input_layer != "X" && !input_layer %in% names(adata\$layers)) {
    stop(paste("Input layer is absent from the filtered AnnData:", input_layer))
}
filtered_layer <- if (input_layer == "X") adata\$X else adata\$layers[[input_layer]]
counts_filt <- t(filtered_layer)
counts_raw  <- t(adata_raw\$X)

if (sum(counts_filt) == 0) stop("Filtered counts matrix is empty - cannot run SoupX.")

srt <- CreateSeuratObject(counts = counts_filt)
srt <- NormalizeData(srt, normalization.method = "LogNormalize", verbose = FALSE)
srt <- FindVariableFeatures(srt, verbose = FALSE)
srt <- ScaleData(srt, verbose = FALSE)
srt <- RunPCA(srt, npcs = npcs, verbose = FALSE)
srt <- FindNeighbors(srt, dims = 1:npcs, verbose = FALSE)
srt <- FindClusters(srt, algorithm = cluster_algorithm, resolution = resolution, verbose = FALSE)

soupx_groups <- setNames(as.character(Idents(srt)), colnames(srt))
rm(srt); gc()

sc <- SoupChannel(counts_raw, counts_filt, calcSoupProfile = FALSE)
soup_prof <- data.frame(
    row.names = rownames(counts_filt),
    est       = rowSums(counts_filt) / sum(counts_filt),
    counts    = rowSums(counts_filt)
)
sc  <- setSoupProfile(sc, soup_prof)
sc  <- setClusters(sc, soupx_groups)
sc  <- autoEstCont(sc, doPlot = FALSE)
out <- adjustCounts(sc, roundToInt = FALSE)

if (output_layer == "X") {
    adata\$X <- t(out)
} else {
    adata\$layers[[output_layer]] <- t(out)
}
write_h5ad(adata, paste0(prefix, ".h5ad"), compression = "gzip")

writeLines(c(
    '"${task.process}":',
    paste("    r-base:", getRversion()),
    paste("    anndatar:", packageVersion("anndataR")),
    paste("    rhdf5:", packageVersion("rhdf5")),
    paste("    seurat:", packageVersion("Seurat")),
    paste("    soupx:", packageVersion("SoupX")),
    paste("    leidenbase:", packageVersion("leidenbase"))
), "versions.yml")
