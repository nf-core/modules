// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SHINYNGS_STATICDIFFERENTIAL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        differential_result: Path,
        sample: Path,
        feature_meta: Path,
        assay_file: List<Path>,
        shinyngs_staticdifferential_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        volcanos_png: file("*/png/volcano.png"),
        volcanos_html: file("*/html/volcano.html", optional: true),
    )

    script:
    // For full list of available args see
    // https://github.com/pinin4fjords/shinyngs/blob/develop/exec/differential_plots.R
    def args = shinyngs_staticdifferential_args ?: ''
    def prefix = output_prefix ?: id
    """
    differential_plots.R \\
        --differential_file "${differential_result}" \\
        --feature_metadata "${feature_meta}" \\
        --outdir "${prefix}" \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}/png && mkdir ${prefix}/html
    touch ${prefix}/png/volcano.png
    touch ${prefix}/html/volcano.html
    """
}
