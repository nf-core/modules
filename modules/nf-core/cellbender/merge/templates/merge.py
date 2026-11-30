#!/usr/bin/env python3

import platform
import sys
from importlib.metadata import version
from pathlib import Path

import anndata as ad
from cellbender.remove_background.downstream import load_anndata_from_input_and_output


def format_yaml_like(data: dict, indent: int = 0) -> str:
    """Formats a dictionary to a YAML-like string.
    Args:
        data (dict): The dictionary to format.
        indent (int): The current indentation level.
    Returns:
        str: A string formatted as YAML.
    """
    yaml_str = ""
    for key, value in data.items():
        spaces = "  " * indent
        if isinstance(value, dict):
            yaml_str += f"{spaces}{key}:\\n{format_yaml_like(value, indent + 1)}"
        else:
            yaml_str += f"{spaces}{key}: {value}\\n"
    return yaml_str


adata = ad.read_h5ad("${filtered}")

adata_cellbender = load_anndata_from_input_and_output("${unfiltered}", "${cellbender_h5}", analyzed_barcodes_only=False)

filtered_id_col = next((col for col in ("gene_ids", "gene_id") if col in adata.var.columns), None)
corrected_id_col = next((col for col in ("gene_ids", "gene_id") if col in adata_cellbender.var.columns), None)
if filtered_id_col and corrected_id_col:
    filtered_genes = adata.var[filtered_id_col]
    corrected_genes = adata_cellbender.var[corrected_id_col]
else:
    filtered_genes = adata.var_names.to_series()
    corrected_genes = adata_cellbender.var_names.to_series()

if filtered_genes.isna().any() or corrected_genes.isna().any():
    raise ValueError("Cannot align matrices with missing gene identifiers")
if not filtered_genes.is_unique or not corrected_genes.is_unique:
    raise ValueError("Cannot align matrices with duplicate gene identifiers")

corrected_positions = {gene: position for position, gene in enumerate(corrected_genes)}
missing = set(filtered_genes) - corrected_positions.keys()
if missing:
    raise ValueError(f"{len(missing)} filtered gene identifiers are absent from the corrected matrix")
adata_cellbender = adata_cellbender[adata.obs_names, [corrected_positions[gene] for gene in filtered_genes]]

if "${output_layer}" == "X":
    adata.X = adata_cellbender.layers["cellbender"]
else:
    adata.layers["${output_layer}"] = adata_cellbender.layers["cellbender"]

adata.write_h5ad("${prefix}.h5ad", compression="gzip")

# Versions

# The Bioconda 0.4.0 build retains the 0.3.2 Python distribution metadata.
record = next(Path(sys.prefix, "conda-meta").glob("cellbender-*.json"), None)
cellbender_version = record.stem.split("-")[1] if record else version("cellbender")
versions = {
    "${task.process}": {
        "python": platform.python_version(),
        "cellbender": cellbender_version,
        "pytorch": version("torch"),
        "webcolors": version("webcolors"),
    }
}

with open("versions.yml", "w") as f:
    f.write(format_yaml_like(versions))
