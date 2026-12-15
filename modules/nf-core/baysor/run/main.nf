// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAYSOR_RUN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        transcripts: Path,
        prior_segmentation: Path?,
        config: Path?,
        scale: String?,
        prior_confidence: String?,
        prior_column: String?,
        polygon_format: String?,
        baysor_run_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        segmentation: tuple(file("${prefix}_segmentation.csv"), file("${prefix}_segmentation_polygons_2d.json")),
    )

    script:
    def args = baysor_run_args ?: ''
    prefix = output_prefix ?: id

    def prior_seg = prior_column ? ":${prior_column}" : (prior_segmentation?.name ?: '')
    def confidence = prior_confidence ? "--prior-segmentation-confidence=${prior_confidence}" : ''
    def scaling_factor = scale ? "--scale=${scale}" : ''
    def config_arg = config ? "--config=${config}" : ''

    // check for valid output polygon format
    def valid_formats = ['GeometryCollectionLegacy', 'GeometryCollection', 'FeatureCollection']
    if ("${!polygon_format}" in valid_formats) {
        error("Invalid output polygon format. Valid options: ${valid_formats.join(', ')}")
    }
    def polygon_fmt = polygon_format ? "--polygon-format=${polygon_format}" : '--polygon-format=FeatureCollection'

    """
    export JULIA_NUM_THREADS=${task.cpus}

    baysor \\
        run \\
        ${transcripts} \\
        ${prior_seg} \\
        ${scaling_factor} \\
        ${confidence} \\
        --output ${prefix}_segmentation.csv \\
        ${config_arg} \\
        ${polygon_fmt} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch "${prefix}_segmentation.csv"
    touch "${prefix}_segmentation_polygons_2d.json"
    """
}
