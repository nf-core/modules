#!/usr/bin/env python3

import os
import platform
from importlib.metadata import version

os.environ["MPLCONFIGDIR"] = "./tmp"
os.environ["NUMBA_CACHE_DIR"] = "./tmp"

import anndata as ad
import doubletdetection
import yaml


def main():
    prefix = "${prefix}"
    adata = ad.read_h5ad("${h5ad}")
    cell_ids = adata.obs_names
    if cell_ids.hasnans or not cell_ids.is_unique or not all(isinstance(cell, str) for cell in cell_ids):
        raise ValueError("Doublet predictions require unique, non-null string cell IDs")

    clf = doubletdetection.BoostClassifier(n_jobs=int("${task.cpus}"))
    doublets = clf.fit(adata.X).predict()
    adata.obs["doublet"] = doublets == 1
    adata.obs["doublet_score"] = clf.doublet_score()
    adata.write_h5ad(f"{prefix}.h5ad", compression="gzip")

    predictions = adata.obs[["doublet"]].rename(columns={"doublet": prefix})
    predictions.reset_index(names="__index__").to_parquet(
        f"{prefix}.parquet", index=False, engine="pyarrow", compression="snappy"
    )
    scores = adata.obs[["doublet_score"]].rename(columns={"doublet_score": "doubletdetection_score"})
    scores.reset_index(names="__index__").to_parquet(
        f"{prefix}.scores.parquet", index=False, engine="pyarrow", compression="snappy"
    )

    versions = {
        "${task.process}": {
            "python": platform.python_version(),
            "anndata": version("anndata"),
            "doubletdetection": version("doubletdetection"),
            "pyarrow": version("pyarrow"),
        }
    }

    with open("versions.yml", "w") as output:
        yaml.safe_dump(versions, output)


if __name__ == "__main__":
    main()
