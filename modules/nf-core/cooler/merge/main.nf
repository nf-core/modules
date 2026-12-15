// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process COOLER_MERGE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cool: List<Path>,
        cooler_merge_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        cool: file("*.cool"),
    )

    script:
    def args = cooler_merge_args ?: ''
    def prefix = output_prefix ?: id
    """
    cooler merge \\
        ${args} \\
        ${prefix}.cool \\
        ${cool.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.cool
    """
}
