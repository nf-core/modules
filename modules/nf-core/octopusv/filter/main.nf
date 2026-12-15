// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_FILTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        svcf_in: Path,
        octopusv_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        svcf: file("*.svcf"),
        json: file("*.json", optional: true),
    )

    script:
    def args = octopusv_filter_args ?: ''
    def prefix = output_prefix ?: id
    def json_summary = args.contains('--json-summary') ? "> ${prefix}.json" : ""
    """
    octopusv filter \\
        -i ${svcf_in} \\
        -o ${prefix}.svcf \\
        ${json_summary} \\
        ${args}
    """

    stub:
    def args = octopusv_filter_args ?: ''
    def prefix = output_prefix ?: id
    def touch_json = args.contains('--json-summary') ? "touch ${prefix}.json" : ""
    """
    echo ${args}

    touch ${prefix}.svcf
    ${touch_json}
    """
}
