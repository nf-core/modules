// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRIMAL {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        aln: Path,
        out_format: String?,
        trimal_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        trimal: file("${prefix}.${out_extension}"),
        summary: file("${prefix}.html", optional: true),
    )

    script:
    def args = trimal_args ?: ''
    prefix = output_prefix ?: id
    out_extension = out_format ? out_format : "trimal"
    """
    trimal \\
        -in ${aln} \\
        -out ${prefix}.${out_extension} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    out_extension = out_format ? out_format : "trimal"
    """
    touch ${prefix}.${out_extension}
    touch ${prefix}.html
    """
}
