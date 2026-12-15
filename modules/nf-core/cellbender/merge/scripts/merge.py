#!/usr/bin/env python3

import sys

import anndata as ad
from cellbender.remove_background.downstream import load_anndata_from_input_and_output

filtered, unfiltered, cellbender_h5, output_layer, prefix = sys.argv[1:6]

adata = ad.read_h5ad(filtered)

adata_cellbender = load_anndata_from_input_and_output(unfiltered, cellbender_h5, analyzed_barcodes_only=False)

adata_cellbender = adata_cellbender[adata.obs_names]

if output_layer == "X":
    adata.X = adata_cellbender.layers["cellbender"]
else:
    adata.layers[output_layer] = adata_cellbender.layers["cellbender"]

adata.write_h5ad(f"{prefix}.h5ad")
