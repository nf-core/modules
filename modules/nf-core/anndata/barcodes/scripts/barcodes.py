#!/usr/bin/env python3

import sys

import anndata as ad
import pandas as pd

barcodes, h5ad, prefix = sys.argv[1:4]

df = pd.read_csv(barcodes, header=None)
adata = ad.read_h5ad(h5ad)

adata = adata[df[0].values]

adata.write_h5ad(f"{prefix}.h5ad", compression="gzip")
