#!/usr/bin/env python3

import platform
from pathlib import Path

import anndata as ad
import pandas as pd
from cellbender.remove_background.downstream import load_anndata_from_input_and_output

adata = ad.read_h5ad("${filtered}")

adata_cellbender = load_anndata_from_input_and_output("${unfiltered}", "${cellbender_h5}", analyzed_barcodes_only=False)

gene_id_columns = ("gene_ids", "gene_id")
filtered_id_col = next((col for col in gene_id_columns if col in adata.var.columns), None)
corrected_id_col = next((col for col in gene_id_columns if col in adata_cellbender.var.columns), None)
if filtered_id_col and corrected_id_col:
    filtered_genes = pd.Index(adata.var[filtered_id_col])
    corrected_genes = pd.Index(adata_cellbender.var[corrected_id_col])
else:
    filtered_genes = adata.var_names
    corrected_genes = adata_cellbender.var_names

if filtered_genes.hasnans or corrected_genes.hasnans:
    raise ValueError("Cannot align matrices with missing gene identifiers")
if not filtered_genes.is_unique or not corrected_genes.is_unique:
    raise ValueError("Cannot align matrices with duplicate gene identifiers")

gene_positions = corrected_genes.get_indexer(filtered_genes)
missing = gene_positions < 0
if missing.any():
    raise ValueError(f"{missing.sum()} filtered gene identifiers are absent from the corrected matrix")
adata_cellbender = adata_cellbender[adata.obs_names, gene_positions]

if "${output_layer}" == "X":
    adata.X = adata_cellbender.layers["cellbender"]
else:
    adata.layers["${output_layer}"] = adata_cellbender.layers["cellbender"]

adata.write_h5ad("${prefix}.h5ad", compression="gzip")

# WARN: The CellBender CLI reports an outdated version. Update the version when bumping the container.
process_name = "${task.process}"
Path("versions.yml").write_text(f'"{process_name}":\\n  python: {platform.python_version()}\\n  cellbender: 0.4.0\\n')
