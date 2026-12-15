// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIZGENPOSTPROCESSING_COMPILETILESEGMENTATION {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_images: Path,
        segmentation_params: Path,
        algorithm_json: Path,
        segmentation_tiles: List<Path>,
        vizgenpostprocessing_compiletilesegmentation_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mosaic_space: file("${prefix}/*_mosaic_space.parquet"),
        micron_space: file("${prefix}/*_micron_space.parquet"),
    )

    script:
    def args = vizgenpostprocessing_compiletilesegmentation_args ?: ''
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/result_tiles
    for segment in ${segmentation_tiles.join(' ')}; do
        cp -d \$segment ${prefix}/result_tiles
    done

    vpt --verbose \\
        compile-tile-segmentation \\
        ${args} \\
        --input-segmentation-parameters ${segmentation_params}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/segmented_micron_space.parquet
    touch ${prefix}/segmented_mosaic_space.parquet
    """
}
