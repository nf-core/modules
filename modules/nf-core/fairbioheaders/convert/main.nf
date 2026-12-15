// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAIRBIOHEADERS_CONVERT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        format: String,
        fairbioheaders_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        metadata: file("${prefix}.${format}"),
    )

    script:
    def args = fairbioheaders_convert_args ?: ''
    prefix = output_prefix ?: "${id}_converted"
    if ("${input}" == "${prefix}.${format}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    // --to follows ext.args so that the format input wins over any --to there.
    """
    bioheaders \\
        convert \\
        ${args} \\
        --to ${format} \\
        ${input} \\
        "${prefix}.${format}"
    """

    stub:
    prefix = output_prefix ?: "${id}_converted"
    if ("${input}" == "${prefix}.${format}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch "${prefix}.${format}"
    """
}
