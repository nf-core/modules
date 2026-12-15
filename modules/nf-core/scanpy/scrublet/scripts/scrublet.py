#!/usr/bin/env python3

import os
import sys

# These are needed to prevent errors during import of scanpy
# when using singularity/apptainer
os.environ["MPLCONFIGDIR"] = "./tmp/mpl"
os.environ["NUMBA_CACHE_DIR"] = "./tmp/numba"

import scanpy as sc
from threadpoolctl import threadpool_limits

threadpool_limits(int(sys.argv[1]))
sc.settings.n_jobs = int(sys.argv[1])

adata = sc.read_h5ad(sys.argv[2])
prefix = sys.argv[3]
batch_col = sys.argv[4]

kwargs = {}
if batch_col and adata.obs[batch_col].nunique() > 1:
    kwargs["batch_key"] = batch_col

sc.pp.scrublet(adata, **kwargs)

adata.obs["predicted_doublet"] = adata.obs["predicted_doublet"].astype(bool)
df = adata.obs[["predicted_doublet"]]
df.columns = [prefix]
df.to_pickle(f"{prefix}.pkl")

adata = adata[~adata.obs["predicted_doublet"]].copy()

adata.write_h5ad(f"{prefix}.h5ad")
