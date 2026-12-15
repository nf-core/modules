#!/usr/bin/env python3

import os
import sys

os.environ.setdefault("TORCHINDUCTOR_CACHE_DIR", os.path.join(os.getcwd(), "torch_cache"))

import anndata as ad
import scvi
from scipy.sparse import csr_matrix
from scvi.external import SCAR
from threadpoolctl import threadpool_limits

threadpool_limits(int(sys.argv[1]))

scvi.settings.seed = 0

adata = ad.read_h5ad(sys.argv[2])
adata_unfiltered = ad.read_h5ad(sys.argv[3])

input_layer = sys.argv[4]
output_layer = sys.argv[5]
max_epochs = sys.argv[6]
n_batch = int(sys.argv[7])

if input_layer != "X" and input_layer not in adata.layers:
    raise ValueError(f"Input layer {input_layer} not found in adata.layers")

SCAR.setup_anndata(adata, layer=None if input_layer == "X" else input_layer)
SCAR.get_ambient_profile(adata, adata_unfiltered, n_batch=n_batch)

vae = SCAR(adata)

# Prevent errors like https://discourse.scverse.org/t/scvi-21618-problem/2294
vae.train(
    max_epochs=int(max_epochs) if max_epochs else None,
    early_stopping=True,
    datasplitter_kwargs={"drop_last": True},
)

if output_layer == "X":
    adata.X = csr_matrix(vae.get_denoised_counts())
else:
    adata.layers[output_layer] = csr_matrix(vae.get_denoised_counts())

del adata.uns["_scvi_uuid"], adata.uns["_scvi_manager_uuid"]

adata.write_h5ad(sys.argv[8] + ".h5ad")
