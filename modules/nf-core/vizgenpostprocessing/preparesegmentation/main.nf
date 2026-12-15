// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIZGENPOSTPROCESSING_PREPARESEGMENTATION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_images: Path,
        um_to_mosaic_file: Path,
        algorithm_json: Path,
        images_regex: String,
        vizgenpostprocessing_preparesegmentation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        segmentation_files: file("${prefix}/*.json"),
    )

    script:
    def args = vizgenpostprocessing_preparesegmentation_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}

    vpt --verbose \\
        prepare-segmentation \\
        ${args} \\
        --segmentation-algorithm ${algorithm_json} \\
        --input-images "${input_images}/${images_regex}" \\
        --input-micron-to-mosaic ${um_to_mosaic_file} \\
        --output-path ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/algorithm_specification.json
    """
}
