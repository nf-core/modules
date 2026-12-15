// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_SUMMARY {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<String>,
        align_report: Set<Path>,
        dedup_report: Set<Path>,
        splitting_report: Set<Path>,
        mbias: Set<Path>
    )

    output:
    record(
        id: id,
        summary: files("*report.{html,txt}"),
    )

    script:
    """
    bismark2summary ${bam.join(' ')}
    """

    stub:
    """
    touch bismark_summary_report.txt
    touch bismark_summary_report.html
    """
}
