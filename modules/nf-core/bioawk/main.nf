// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIOAWK {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        program_file: Path?,
        disable_redirect_output: Boolean?,
        output_file_extension: String,
        bioawk_args: String?,
        bioawk_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.${output_file_extension}"),
    )

    script:
    def args = bioawk_args ?: ''
    def args2 = bioawk_args2 ?: ''
    def program = program_file ? "-f ${program_file}" : args2
    def prefix = output_prefix ?: id
    def output_cmd = output_file_extension.endsWith("gz") ? "| gzip > ${prefix}.${output_file_extension}" : "> ${prefix}.${output_file_extension}"
    def outputs = disable_redirect_output ? "" : output_cmd

    if ("${input}" == "${prefix}.${output_file_extension}") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    bioawk \\
        ${args} \\
        ${program} \\
        ${input} \\
        ${outputs}
    """

    stub:
    def prefix = output_prefix ?: id
    def create_cmd = output_file_extension.endsWith("gz") ? "echo '' | gzip >" : "touch"
    """
    ${create_cmd} ${prefix}.${output_file_extension}
    """
}
