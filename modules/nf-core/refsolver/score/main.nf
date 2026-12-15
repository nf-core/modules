// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process REFSOLVER_SCORE {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        query: Path,
        reference: Path,
        refsolver_score_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("${prefix}.${suffix}"),
    )

    script:
    def args = refsolver_score_args ?: ''
    prefix = output_prefix ?: id
    suffix = args.contains("json") ? "json" : args.contains("tsv") ? "tsv" : "txt"
    """
    ref-solver \\
        score \\
        ${args} \\
        ${query} \\
        ${reference} \\
        > ${prefix}.${suffix}
    """

    stub:
    def args = refsolver_score_args ?: ''
    prefix = output_prefix ?: id
    suffix = args.contains("json") ? "json" : args.contains("tsv") ? "tsv" : "txt"
    """
    touch ${prefix}.${suffix}
    """
}
