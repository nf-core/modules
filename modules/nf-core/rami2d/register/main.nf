// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RAMI2D_REGISTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fixed_img: Path,
        moving_img: Path,
        markers: Path?,
        ifix: String,
        imov: String,
        mpp_fix: String,
        mpp_mov: String,
        mpp_reg: String,
        rami2d_register_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        registered_image: file("${prefix}/*.ome.tif"),
        qc_dir: file("${prefix}/qc", type: 'dir'),
    )

    script:
    def args = rami2d_register_args ?: ''
    prefix = output_prefix ?: id
    def markers_arg = markers ? "-m ${markers}" : ""
    """
    export MPLCONFIGDIR=./matplotlib_cache
    export XDG_CACHE_HOME=./.cache
    export FONTCONFIG_PATH=./.cache/fontconfig

    mkdir -p ${prefix}

    rami2d-register \\
        -fix ${fixed_img} \\
        -mov ${moving_img} \\
        -ifix ${ifix} \\
        -imov ${imov} \\
        -mpp-fix ${mpp_fix} \\
        -mpp-mov ${mpp_mov} \\
        -mpp-reg ${mpp_reg} \\
        -o ${prefix} \\
        ${markers_arg} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    mkdir -p ${prefix}/qc/refchns
    mkdir -p ${prefix}/qc/keypoints
    mkdir -p ${prefix}/qc/fullres_trf

    touch ${prefix}/${moving_img.baseName}_registered.ome.tif
    touch ${prefix}/qc/refchns/elastix.log
    touch ${prefix}/qc/fullres_trf/transform.txt
    """
}
