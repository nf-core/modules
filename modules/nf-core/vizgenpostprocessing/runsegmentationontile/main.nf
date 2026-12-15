// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIZGENPOSTPROCESSING_RUNSEGMENTATIONONTILE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_images: Path,
        segmentation_params: Path,
        tile_index: Integer,
        algorithm_json: Path,
        custom_weights: Path?,
        vizgenpostprocessing_runsegmentationontile_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        segmented_tile: file("${prefix}/result_tiles/*.parquet"),
    )

    script:
    def args = vizgenpostprocessing_runsegmentationontile_args ?: ''
    prefix = output_prefix ?: id
    """
    vpt --verbose \\
        run-segmentation-on-tile \\
        ${args} \\
        --input-segmentation-parameters ${segmentation_params} \\
        --tile-index ${tile_index}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/result_tiles
    touch ${prefix}/result_tiles/cell_0.parquet
    """
}
