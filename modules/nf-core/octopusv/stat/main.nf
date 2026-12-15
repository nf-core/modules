// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_STAT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        svcf: Path,
        octopusv_stat_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        json: file("*.json", optional: true),
        txt: file("*.txt", optional: true),
        html: file("*.html", optional: true),
    )

    script:
    def args = octopusv_stat_args ?: ''
    def prefix = output_prefix ?: id

    def want_json = args.tokenize().contains('--json')
    def want_report = args.tokenize().contains('--report')

    // Remove output-mode flags because the module handles them below.
    def ext_args = args
        .replaceAll(/(^|\s)--json(?=\s|$)/, ' ')
        .replaceAll(/(^|\s)--report(?=\s|$)/, ' ')
        .trim()

    def json_command = want_json
        ? """
    octopusv stat \\
        --input-file ${svcf} \\
        --output-file ${prefix}.json \\
        --json \\
        ${ext_args}
    """
        : ''

    def text_command = !want_json
        ? """
    octopusv stat \\
        --input-file ${svcf} \\
        --output-file ${prefix}.txt \\
        ${ext_args} \\
        ${want_report ? '--report' : ''}
    """
        : ''

    // JSON and report require separate invocations now
    def json_report_command = want_json && want_report
        ? """
    octopusv stat \\
        --input-file ${svcf} \\
        --output-file ${prefix}.txt \\
        ${ext_args} \\
        --report

    rm ${prefix}.txt
    """
        : ''

    """
    ${json_command}
    ${text_command}
    ${json_report_command}
    """

    stub:
    def args = octopusv_stat_args ?: ''
    def prefix = output_prefix ?: id

    def want_json = args.tokenize().contains('--json')
    def want_report = args.tokenize().contains('--report')

    def json_output = want_json ? "touch ${prefix}.json" : ''
    def text_output = !want_json ? "touch ${prefix}.txt" : ''
    def html_output = want_report ? "touch ${prefix}.html" : ''

    """
    echo ${args}

    ${json_output}
    ${text_output}
    ${html_output}
    """
}
