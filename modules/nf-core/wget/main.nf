// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WGET {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        url: String,
        suffix: String,
        wget_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        outfile: file("${prefix}.${suffix}"),
    )

    script:
    def args = wget_args ?: ''
    prefix = output_prefix ?: id
    """
    wget \\
        -O - \\
        ${args} \\
        ${url} \\
        > ${prefix}.${suffix}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.${suffix}
    """
}
