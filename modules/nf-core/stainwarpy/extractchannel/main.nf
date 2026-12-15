// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process STAINWARPY_EXTRACTCHANNEL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        multiplx_img: Path,
        stainwarpy_extractchannel_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        single_ch_image: file("*_multiplexed_single_channel_img.ome.tif"),
    )

    script:
    def args = stainwarpy_extractchannel_args ?: ''
    def prefix = output_prefix ?: id
    """
    stainwarpy \\
        extract-channel \\
        ${multiplx_img} \\
        . \\
        ${args}

    mv multiplexed_single_channel_img.ome.tif ${prefix}_multiplexed_single_channel_img.ome.tif
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_multiplexed_single_channel_img.ome.tif
    """
}
