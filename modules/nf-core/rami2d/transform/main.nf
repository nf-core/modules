// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAMI2D_TRANSFORM {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        image_file: Path,
        transform_dir: Path,
        markers: Path?,
        mpp: String,
        rami2d_transform_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        transformed_image: file("${prefix}/*transformed.ome.tif"),
    )

    script:
    def args = rami2d_transform_args ?: ''
    prefix = output_prefix ?: id
    def markers_arg = markers ? "-m ${markers}" : ""

    """
    export MPLCONFIGDIR=./matplotlib_cache
    export XDG_CACHE_HOME=./.cache
    export FONTCONFIG_PATH=./.cache/fontconfig

    mkdir -p ${prefix}

    rami2d-transform \\
        -i ${image_file} \\
        -mpp ${mpp} \\
        -tdir ${transform_dir} \\
        -o ${prefix} \\
        ${markers_arg} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}
    touch ${prefix}/${image_file.baseName}_transformed.ome.tif
    """
}
