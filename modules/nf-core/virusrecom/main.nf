// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VIRUSRECOM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        alignment: Path?,
        mapping: Path?,
        iwic: Path?,
        query: String,
        virusrecom_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        results: file("${prefix}/", type: 'dir'),
    )

    script:
    def args = virusrecom_args ?: ''
    prefix = output_prefix ?: id
    def use_iwic = iwic ? true : false
    def input_cmd = use_iwic ? "-iwic ${iwic}" : "-a ${alignment}"
    def map_cmd = use_iwic ? "" : "-map ${mapping}"
    """
    virusrecom \\
        ${input_cmd} \\
        ${map_cmd} \\
        -q ${query} \\
        -o ${prefix} \\
        -t ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    mkdir -p ${prefix}
    touch ${prefix}/stub_output.txt
    """
}
