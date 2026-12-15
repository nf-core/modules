// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OCTOPUSV_SUBSET {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        svcf_in: Path,
        sample_file: Path?,
        caller_file: Path?,
        octopusv_subset_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        svcf: file("*.svcf"),
        json: file("*.json", optional: true),
    )

    script:
    def args = octopusv_subset_args ?: ''
    def prefix = output_prefix ?: id
    def sample_file_arg = sample_file ? "--sample-file ${sample_file}" : ''
    def caller_file_arg = caller_file ? "--caller-file ${caller_file}" : ''
    def json_summary = args.contains('--json-summary') ? "> ${prefix}.json" : ""
    """
    octopusv subset \\
        --input-file ${svcf_in} \\
        --output-file ${prefix}.svcf \\
        ${sample_file_arg} \\
        ${caller_file_arg} \\
        ${json_summary} \\
        ${args}
    """

    stub:
    def args = octopusv_subset_args ?: ''
    def prefix = output_prefix ?: id
    def sample_file_arg = sample_file ? "--sample-file ${sample_file}" : ''
    def caller_file_arg = caller_file ? "--caller-file ${caller_file}" : ''
    def touch_json = args.contains('--json-summary') ? "touch ${prefix}.json" : ""
    """
    echo ${sample_file_arg} ${caller_file_arg} ${args}

    touch ${prefix}.svcf
    ${touch_json}
    """
}
