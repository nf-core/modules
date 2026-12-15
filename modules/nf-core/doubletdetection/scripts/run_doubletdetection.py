#!/usr/bin/env python3

import os
import sys

os.environ["MPLCONFIGDIR"] = "./tmp"
os.environ["NUMBA_CACHE_DIR"] = "./tmp"

import anndata as ad
import doubletdetection

h5ad = sys.argv[1]
cpus = sys.argv[2]
prefix = sys.argv[3]

adata = ad.read_h5ad(h5ad)

clf = doubletdetection.BoostClassifier(n_jobs=int(cpus))
doublets = clf.fit(adata.X).predict()
scores = clf.doublet_score()

adata.obs["doublet"] = [label == 1 for label in doublets]
adata.obs["doublet_score"] = scores

adata.write_h5ad(f"{prefix}.h5ad")

df = adata.obs[["doublet"]]
df.columns = [prefix]
df.to_pickle(f"{prefix}.pkl")
