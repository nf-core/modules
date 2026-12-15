#!/usr/bin/env python

import os

os.environ["NUMBA_CACHE_DIR"] = "/tmp/"

import sys

import metaspace_converter as mc
from metaspace import SMInstance


def str_to_bool(value):
    if value.lower() in ["true", "1", "t", "y", "yes"]:
        return True
    elif value.lower() in ["false", "0", "f", "n", "no"]:
        return False
    else:
        raise ValueError("Boolean value expected.")


ds_id, database_name, database_version, fdr, use_tic, metadata_as_obs = sys.argv[1:7]

sm = SMInstance()
ds = sm.dataset(id=ds_id)

annot_dbs = [(db.name, db.version) for db in ds.database_details]
annot_lengths = [len(ds.annotations(database=i, fdr=float(fdr))) for i in annot_dbs]
max_annot_idx = annot_lengths.index(max(annot_lengths))
input_db = (database_name, database_version)
if input_db not in annot_dbs:
    db = annot_dbs[max_annot_idx]
else:
    db = input_db

adata = mc.metaspace_to_anndata(
    dataset=ds,
    use_tic=str_to_bool(use_tic),
    metadata_as_obs=str_to_bool(metadata_as_obs),
    fdr=float(fdr),
    database=db,
)

sdata = mc.metaspace_to_spatialdata(
    dataset=ds,
    use_tic=str_to_bool(use_tic),
    metadata_as_obs=str_to_bool(metadata_as_obs),
    fdr=float(fdr),
    database=db,
)

adata.write_h5ad(f"AnnData_{ds_id}.h5ad")
sdata.write(f"SpatialData_{ds_id}.zarr", overwrite=True)

