// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process WIPERTOOLS_REPORTGATHER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        report: List<Path>,
        wipertools_reportgather_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        gathered_report: file("${prefix}.report"),
    )

    script:
    def args = wipertools_reportgather_args ?: ''
    prefix = output_prefix ?: "${id}_gather"

    // Check if the output file name is in the list of input files
    if (report.any { file -> file.name == "${prefix}.report" }) {
        error('Output file name "${prefix}.report" matches one of the input files. Use "output_prefix" to disambiguate!.')
    }

    """
    wipertools \\
        reportgather \\
        -r ${report.join(' ')} \\
        -f ${prefix}.report \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_gather"

    // Check if the output file name is in the list of input files
    if (report.any { file -> file.name == "${prefix}.report" }) {
        error('Output file name "${prefix}.report" matches one of the input files. Use "output_prefix" to disambiguate!.')
    }

    """
    touch ${prefix}.report
    """
}
