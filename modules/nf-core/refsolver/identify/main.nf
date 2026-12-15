// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REFSOLVER_IDENTIFY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path,
        refsolver_identify_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}.${suffix}"),
    )

    script:
    def args = refsolver_identify_args ?: ''
    prefix = output_prefix ?: id
    suffix = args.contains("json") ? "json" : args.contains("tsv") ? "tsv" : "txt"
    """
    ref-solver \\
        identify \\
        ${args} \\
        ${alignment} \\
        > ${prefix}.${suffix}
    """

    stub:
    def args = refsolver_identify_args ?: ''
    prefix = output_prefix ?: id
    suffix = args.contains("json") ? "json" : args.contains("tsv") ? "tsv" : "txt"
    """
    touch ${prefix}.${suffix}
    """
}
