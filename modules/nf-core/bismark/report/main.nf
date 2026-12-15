// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_REPORT {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        align_report: Path,
        dedup_report: Path?,
        splitting_report: Path,
        mbias: Path,
        bismark_report_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: files("*report.{html,txt}"),
    )

    script:
    def args = bismark_report_args ?: ''
    """
    bismark2report ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.report.txt
    touch ${prefix}.report.html
    """
}
