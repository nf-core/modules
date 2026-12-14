#!/usr/bin/env python3
"""Estimate flat-field and dark-field illumination profiles with BaSiCPy.

Adapted from the main.py wrapper of https://github.com/labsyspharm/basicpy-docker-mcmicro,
but reads (OME-)TIFF files with tifffile instead of Bio-Formats, so no Java runtime is needed.
Command-line flags passed through task.ext.args are the same as in the original wrapper.
"""

import argparse
import logging
import shlex

import jax
import numpy as np
import tifffile
from basicpy import BaSiC

logging.basicConfig(
    format="%(asctime)s %(name)-20s %(levelname)-8s : %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    level=logging.WARNING,
    force=True,
)
logger = logging.getLogger("basicpy")
logger.setLevel(logging.INFO)


def parse_args(argv):
    parser = argparse.ArgumentParser(description="Calculate flatfield and darkfield profiles with BaSiCPy.")
    parser.add_argument("-sf", "--smoothness_flatfield", type=float, default=2.5)
    parser.add_argument("-sd", "--smoothness_darkfield", type=float, default=5.0)
    parser.add_argument("-sc", "--sparse_cost_darkfield", type=float, default=0.01)
    parser.add_argument("-mi", "--max_reweight_iterations", type=int, default=20)
    parser.add_argument("-df", "--darkfield", action="store_true", help="Also estimate the darkfield.")
    # The original wrapper enabled autotuning when -na/--no_autotune was given; keep them as aliases.
    parser.add_argument("--autotune", "-na", "--no_autotune", dest="autotune", action="store_true")
    parser.add_argument("-ie", "--ignore_single_image_error", action="store_true")
    parser.add_argument("-f", "--fitting_mode", choices=["ladmap", "approximate"], default="ladmap")
    parser.add_argument("-d", "--device", choices=["cpu", "gpu"], default="cpu")
    parser.add_argument("-s", "--sort_intensity", action="store_true")
    parser.add_argument(
        "--fourier_l0_norm_cost_coef", dest="autotune_fourier_l0_norm_cost_coef", type=float, default=1e4
    )
    return parser.parse_args(argv)


def channel_layout(series):
    """Return (n_channels, how channels are stored) for a series: 'C' axis, 'S' samples, or none."""
    axes, shape = series.axes, series.shape
    if "C" in axes:
        return shape[axes.index("C")], "C"
    if "S" in axes:
        return shape[axes.index("S")], "S"
    return 1, None


def read_channel(series, channel):
    """Read all planes of one channel from a series as an array of shape (images, Y, X)."""
    n_channels, where = channel_layout(series)
    axes = series.axes
    data = series.asarray()
    if where is not None:
        data = np.take(data, channel, axis=axes.index(where))
        axes = axes.replace(where, "")
    # move Y and X to the end and flatten everything else (time, z, ...) into one image axis
    order = [i for i, a in enumerate(axes) if a not in "YX"] + [axes.index("Y"), axes.index("X")]
    data = np.transpose(data, order)
    return data.reshape(-1, *data.shape[-2:])


def main():
    args = parse_args(shlex.split(r"""${task.ext.args ?: ''}"""))

    if args.device == "cpu":
        jax.config.update("jax_platforms", "cpu")

    basic = BaSiC(
        smoothness_flatfield=args.smoothness_flatfield,
        smoothness_darkfield=args.smoothness_darkfield,
        sparse_cost_darkfield=args.sparse_cost_darkfield,
        max_reweight_iterations=args.max_reweight_iterations,
        fitting_mode=args.fitting_mode,
        get_darkfield=args.darkfield,
        sort_intensity=args.sort_intensity,
        resize_mode="skimage",
    )

    with tifffile.TiffFile("${image}") as tif:
        # Every series is one field/scene; drop series that do not match the first one
        # (e.g. thumbnail or label images), like the original wrapper did.
        reference = tif.series[0]
        n_channels = channel_layout(reference)[0]
        ref_yx = (reference.shape[reference.axes.index("Y")], reference.shape[reference.axes.index("X")])
        series_list = []
        for series in tif.series:
            yx = (series.shape[series.axes.index("Y")], series.shape[series.axes.index("X")])
            if channel_layout(series)[0] == n_channels and yx == ref_yx:
                series_list.append(series)
            else:
                logger.warning(f"Skipping series {series.index} with axes {series.axes} and shape {series.shape}")
        logger.info(f"Using {len(series_list)} series with {n_channels} channel(s) each")

        flatfields = []
        darkfields = []
        for channel in range(n_channels):
            logger.info(f"Begin processing channel {channel + 1}")
            images = np.concatenate([read_channel(series, channel) for series in series_list])
            if images.shape[0] < 2 and not args.ignore_single_image_error:
                raise RuntimeError("The image is single sited. Was it saved in the correct way?")
            if args.autotune:
                logger.info("Autotuning parameters")
                basic.autotune(images, fourier_l0_norm_cost_coef=args.autotune_fourier_l0_norm_cost_coef)
            logger.info("Generating illumination correction profiles")
            basic.fit(images)
            flatfields.append(basic.flatfield)
            darkfields.append(basic.darkfield)
            logger.info(f"End processing channel {channel + 1}")

    tiff_kwargs = dict(photometric="minisblack", compression="adobe_deflate", predictor=True, ome=True)
    tifffile.imwrite("${prefix}-ffp.ome.tif", np.array(flatfields), **tiff_kwargs)
    tifffile.imwrite("${prefix}-dfp.ome.tif", np.array(darkfields), **tiff_kwargs)


if __name__ == "__main__":
    main()
