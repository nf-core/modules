#!/usr/bin/env python3

"""
Author:
    Leon Hafner

Copyright (c) 2024, Leon Hafner. All rights reserved.

License: MIT License
"""

import sys

import anndata as ad

h5ad, size_type_arg, prefix = sys.argv[1:4]

adata = ad.read_h5ad(h5ad, backed="r")

size_functions = {
    "cells": lambda: adata.n_obs,
    "genes": lambda: adata.n_vars,
    "obs": lambda: adata.n_obs,
    "var": lambda: adata.n_vars,
}

size_type = size_type_arg.lower()
if size_type not in size_functions:
    raise ValueError(f"Size type must be one of {', '.join(size_functions.keys())}.")

size = size_functions[size_type]()

with open(f"{prefix}.txt", "w") as f:
    f.write(str(size))
