#!/usr/bin/env python3

import platform

import anndata as ad
import pandas as pd
import yaml


def read_samplesheet(samplesheet):
    df = pd.read_csv(samplesheet)

    # Collapse replicates into one row per sample, keeping unique values
    return df.groupby("sample").agg(lambda column: ",".join(column.astype(str).unique()))


def concat_h5ad(h5ad_files):
    dict_of_h5ad = {}

    # Sorted so the output is the same on every run
    for path in sorted(h5ad_files):
        name = path.removesuffix(".h5ad")
        adata = ad.read_h5ad(path)

        if "sample" not in adata.obs:
            adata.obs["sample"] = name

        dict_of_h5ad[name] = adata

    # index_unique keeps barcodes unique across samples
    return ad.concat(dict_of_h5ad, merge="unique", index_unique="_")


def dump_versions():
    versions = {
        "${task.process}": {
            "python": platform.python_version(),
            "anndata": ad.__version__,
            "pandas": pd.__version__,
        }
    }

    with open("versions.yml", "w") as f:
        yaml.dump(versions, f)


if __name__ == "__main__":
    adata = concat_h5ad("${h5ads}".split())

    samplesheet = "${samplesheet}"
    if samplesheet:
        df_samplesheet = read_samplesheet(samplesheet)
        missing = sorted(set(adata.obs["sample"]) - set(df_samplesheet.index))
        if missing:
            raise ValueError("Samples not found in the samplesheet: " + ", ".join(missing))
        adata.obs = adata.obs.join(df_samplesheet, on="sample", how="left")
        adata.obs[df_samplesheet.columns] = adata.obs[df_samplesheet.columns].astype(str)

    adata.write_h5ad("${prefix}.h5ad")

    dump_versions()
