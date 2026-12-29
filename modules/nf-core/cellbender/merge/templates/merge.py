#!/usr/bin/env python3

import platform
import subprocess
from base64 import b64decode
from pathlib import Path

import anndata as ad
import pandas as pd
from cellbender.remove_background.downstream import load_anndata_from_input_and_output

adata = ad.read_h5ad("${filtered}")

adata_cellbender = load_anndata_from_input_and_output("${unfiltered}", "${cellbender_h5}", analyzed_barcodes_only=False)

gene_id_column = b64decode("${(gene_id_column ?: '').getBytes('UTF-8').encodeBase64()}").decode()
if gene_id_column:
    if gene_id_column not in adata.var:
        raise ValueError(f"Gene ID column {gene_id_column!r} is absent from the filtered AnnData")
    if "gene_id" not in adata_cellbender.var:
        raise ValueError("The CellBender output has no gene IDs")
    filtered_genes = pd.Index(adata.var[gene_id_column])
    corrected_genes = pd.Index(adata_cellbender.var["gene_id"])
else:
    filtered_genes = adata.var_names
    corrected_genes = adata_cellbender.var_names

if filtered_genes.hasnans or corrected_genes.hasnans:
    raise ValueError("Cannot align matrices with missing gene identifiers")
if not filtered_genes.is_unique or not corrected_genes.is_unique:
    raise ValueError(
        "Cannot align matrices with duplicate gene identifiers. If gene names are duplicated, set gene_id_column to a column with unique gene IDs"
    )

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

cellbender_version = subprocess.check_output(["cellbender", "--version"], text=True).strip()
process_name = "${task.process}"
Path("versions.yml").write_text(
    f'"{process_name}":\\n  python: {platform.python_version()}\\n  cellbender: {cellbender_version}\\n'
)
