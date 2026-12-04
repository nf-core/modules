#!/usr/bin/env python3
"""Run scimap's spatial LDA on a phenotyped cell table and plot the resulting cellular neighborhoods.

Adapted from scripts/spatialLDA.py of the ghcr.io/schapirolabor/scimap:0.0.6 container.
Command-line flags passed through task.ext.args are the same as in the original script.
"""

import argparse
import os
import shlex

# numba (used by scimap) and matplotlib need a writable cache directory
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(os.getcwd(), "numba_cache"))
os.environ.setdefault("MPLCONFIGDIR", os.getcwd())

import anndata  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import plotly.express as px  # noqa: E402
import scimap as sm  # noqa: E402

# backslashes would have to be escaped in a Nextflow template, so build the line break from its code point
NEWLINE = chr(10)


def parse_args(argv):
    parser = argparse.ArgumentParser(description="SpatialLDA for MCMICRO")
    parser.add_argument(
        "-p", "--phenotype", dest="phenotype", default="phenotype", help="Phenotype column name in the input file"
    )
    parser.add_argument(
        "-x", "--x-coordinate", dest="x", default="X_centroid", help="X coordinate column name in the input file"
    )
    parser.add_argument(
        "-y", "--y-coordinate", dest="y", default="Y_centroid", help="Y coordinate column name in the input file"
    )
    parser.add_argument(
        "-s", "--sample-id", dest="sampleid", default="sampleid", help="Sampleid column name in the input file"
    )
    parser.add_argument("-r", "--radius", dest="radius", type=int, default=30, help="Radius for the neighborhood")
    parser.add_argument(
        "-n", "--num-motifs", dest="num_motifs", type=int, default=10, help="Number of motifs to use in spatialLDA"
    )
    parser.add_argument(
        "-k", "--knn", dest="knn", type=int, default=10, help="Number of neighbors to use in spatialLDA"
    )
    parser.add_argument(
        "-m",
        "--method",
        dest="method",
        default="radius",
        choices=["radius", "knn"],
        help="Method to use in spatialLDA",
    )
    return parser.parse_args(argv)


def annotate_fractions(ax):
    """Write the percentage onto every bar segment that is large enough to hold it."""
    for p in ax.patches:
        width, height = p.get_width(), p.get_height()
        x, y = p.get_xy()
        if height > 0.015:
            ax.text(
                x + width / 2,
                y + height / 2,
                f"{height * 100:.0f}%",
                horizontalalignment="center",
                verticalalignment="center",
            )


def move_legend_outside(ax, title):
    """Shrink the axis by 20% and put the legend to the right of it."""
    box = ax.get_position()
    ax.set_position([box.x0, box.y0, box.width * 0.8, box.height])
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), title=title)


def plot_motifs_ct_composition(adata, ax):
    """Stacked bar plot of the cell type composition of each cellular neighborhood (CN)."""
    df = adata.obs.groupby("phenotype")["CN"].value_counts().unstack()
    df = df.fillna(0).astype(int)
    df = df / df.sum(axis=0)

    df.T.plot(kind="bar", stacked=True, log=False, ax=ax, cmap="tab20")
    ax.get_yaxis().set_visible(False)
    ax.set_ylabel("Cellular composition fraction")
    ax.set_xlabel("Cellular neighborhoods")
    ax.set_title("Cellular composition of cellular neighborhoods")
    move_legend_outside(ax, "Cell clusters")
    annotate_fractions(ax)
    return ax


def plot_sample_motifs(adata, ax):
    """Single stacked bar with the fraction of cells in each cellular neighborhood."""
    df = adata.obs["CN"].value_counts().to_frame()
    df = df.fillna(0).astype(int)
    df = df / df.sum(axis=0)

    df.T.plot(kind="bar", stacked=True, colormap="tab10", log=False, ax=ax)
    ax.get_yaxis().set_visible(False)
    ax.get_xaxis().set_visible(False)
    ax.set_ylabel("Cellular neighborhoods of tissue")
    move_legend_outside(ax, "Cellular" + NEWLINE + "neighborhoods")
    annotate_fractions(ax)
    return ax


def plot_neighborhood_composition(adata, output):
    fig, (ax1, ax2) = plt.subplots(1, 2, sharey=True, gridspec_kw={"width_ratios": [1, 4]}, figsize=(20, 7))
    plot_sample_motifs(adata, ax=ax1)
    plot_motifs_ct_composition(adata, ax=ax2)
    fig.savefig(output, dpi=300, bbox_inches="tight")


def plot_motifs_locations(adata, x, y, output):
    df = pd.DataFrame({"X": adata.obs[x], "Y": adata.obs[y], "CN": adata.obs["CN"]})
    fig = px.scatter(df, x="X", y="Y", color="CN", title="Motif locations")
    fig.update_traces(marker=dict(size=15), selector=dict(mode="markers"))
    fig.write_html(output)


def main():
    args = parse_args(shlex.split(r"""${task.ext.args ?: ''}"""))

    data = pd.read_csv("${phenotyped}")

    # spatial LDA only uses the phenotypes and coordinates, but AnnData needs an expression matrix:
    # fill it with random marker intensities
    rng = np.random.default_rng(42)
    data["A"] = rng.integers(1, 101, size=len(data))
    data["B"] = rng.integers(1, 101, size=len(data))

    celltype_columns = [args.sampleid, args.x, args.y, args.phenotype]
    adata = anndata.AnnData(X=data[["A", "B"]].values, obs=data[celltype_columns])

    label = f"spatialLDA_{args.num_motifs}_{args.method}_{args.radius}"
    sm.tl.spatial_lda(
        adata,
        x_coordinate=args.x,
        y_coordinate=args.y,
        phenotype=args.phenotype,
        method=args.method,
        radius=args.radius,
        knn=args.knn,
        imageid=args.sampleid,
        num_motifs=args.num_motifs,
        random_state=42,
        subset=None,
        label=label,
    )

    # CN = cellular neighborhood: the most likely motif of each cell
    adata.obs["CN"] = adata.uns[label].idxmax(axis=1)

    plot_neighborhood_composition(adata, "${prefix}.png")
    plot_motifs_locations(adata, args.x, args.y, "${prefix}.html")
    adata.obs.to_csv("${prefix}.csv", index=False)


if __name__ == "__main__":
    main()
