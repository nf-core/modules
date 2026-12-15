// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HAMRONIZATION_SUMMARIZE {
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reports: List<Path>,
        format: String,
        hamronization_summarize_args: String?
    )

    output:
    record(
        id: id,
        json: file("hamronization_combined_report.json", optional: true),
        tsv: file("hamronization_combined_report.tsv", optional: true),
        html: file("hamronization_combined_report.html", optional: true),
    )

    script:
    def args = hamronization_summarize_args ?: ''
    def outformat = format == 'interactive' ? 'html' : format
    """
    hamronize \\
        summarize \\
        ${reports.join(' ')} \\
        -t ${format} \\
        ${args} \\
        -o hamronization_combined_report.${outformat}
    """

    stub:
    def outformat = format == 'interactive' ? 'html' : format
    """
    touch hamronization_combined_report.${outformat}
    """
}
