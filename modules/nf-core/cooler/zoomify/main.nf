// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLER_ZOOMIFY {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cool: Path,
        cooler_zoomify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mcool: file("*.mcool"),
    )

    script:
    def args = cooler_zoomify_args ?: ''
    def prefix = output_prefix ?: id
    """
    cooler zoomify \\
        ${args} \\
        -n ${task.cpus} \\
        -o ${prefix}.mcool \\
        ${cool}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.mcool
    """
}
