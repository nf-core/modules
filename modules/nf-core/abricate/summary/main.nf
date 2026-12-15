// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ABRICATE_SUMMARY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reports: List<Path>,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.txt"),
    )

    script:
    prefix = output_prefix ?: id
    """
    abricate \\
        --summary \\
        ${reports.join(' ')} > ${prefix}.txt
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.txt
    """
}
