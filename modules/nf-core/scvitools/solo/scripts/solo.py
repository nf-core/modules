#!/usr/bin/env python3

import os
import sys

os.environ["MPLCONFIGDIR"] = "./tmp"
os.environ.setdefault("TORCHINDUCTOR_CACHE_DIR", os.path.join(os.getcwd(), "torch_cache"))

import anndata as ad
import scvi
import torch
from scvi.external import SOLO
from scvi.model import SCVI
from threadpoolctl import threadpool_limits

torch.set_float32_matmul_precision("medium")
scvi.settings.seed = 0

threadpool_limits(int(sys.argv[1]))
scvi.settings.num_threads = int(sys.argv[1])

batch_key = sys.argv[3]
max_epochs = sys.argv[4]


def train_model(model):
    if sys.argv[2] == "true":
        model.to_device(0)

    model.train(max_epochs=int(max_epochs) if max_epochs else None, datasplitter_kwargs={"drop_last": True})


adata = ad.read_h5ad(sys.argv[5])

if batch_key:
    SCVI.setup_anndata(adata, batch_key=batch_key)
else:
    SCVI.setup_anndata(adata)

model = SCVI(adata)

train_model(model)

adata.obs["doublet"] = False

batches = adata.obs[batch_key].unique() if batch_key else [0]
for batch in batches:
    model = SOLO.from_scvi_model(model, restrict_to_batch=batch if len(batches) > 1 else None)

    train_model(model)
    result = model.predict(False)

    doublets = result[result == "doublet"].index.tolist()
    adata.obs.loc[doublets, "doublet"] = True


df = adata.obs[["doublet"]]
df.columns = [sys.argv[6]]
df.to_pickle(sys.argv[6] + ".pkl")

adata = adata[~adata.obs["doublet"]].copy()
adata.obs.drop("doublet", axis=1, inplace=True)

del adata.uns["_scvi_manager_uuid"]
del adata.uns["_scvi_uuid"]

adata.write_h5ad(sys.argv[6] + ".h5ad")
