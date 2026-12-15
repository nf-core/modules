// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAWK {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>?,
        suffix: String?,
        program_file: Path?,
        disable_redirect_output: Boolean,
        gawk_args: String?,
        gawk_program_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("*.${out_suffix}"),
    )

    script:
    def args = gawk_args ?: '' // args is used for the main arguments of the tool
    def args2 = gawk_program_args ?: '' // args2 is used to specify a program when no program file has been given
    prefix = output_prefix ?: id
    def inputs = input ?: []

    if (!suffix) {
        if (inputs) {
            out_suffix = inputs[0].extension // use the first extension of the input files
        }
        else {
            error("suffix not set and no input provided")
        }
    }
    else {
        out_suffix = suffix
    }

    def program = program_file ? "-f ${program_file}" : args2
    def lst_gz = inputs.findAll { file -> file.extension.endsWith("gz") }.collect { file -> "${file}" }
    def unzip = lst_gz ? "gunzip -q -f ${lst_gz.join(" ")}" : ""
    def input_cmd = inputs.collect { file -> "${file}".replaceFirst(/\.gz$/, '') }.join(" ")
    def output_cmd = out_suffix.endsWith("gz") ? "| gzip > ${prefix}.${out_suffix}" : "> ${prefix}.${out_suffix}"
    def output = disable_redirect_output ? "" : output_cmd
    def cleanup = lst_gz ? "rm ${lst_gz.collect { file -> file.replaceFirst(/\.gz$/, '') }.join(" ")}" : ""

    if (inputs.any { file -> file.name == "${prefix}.${out_suffix}" }) {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    """
    ${unzip}

    awk \\
        ${args} \\
        ${program} \\
        ${input_cmd} \\
        ${output}

    ${cleanup}
    """

    stub:
    prefix = output_prefix ?: id
    def inputs = input ?: []

    if (!suffix) {
        if (inputs) {
            out_suffix = inputs[0].extension // use the first extension of the input files
        }
        else {
            error("suffix not set and no input provided")
        }
    }
    else {
        out_suffix = suffix
    }

    def create_cmd = out_suffix.endsWith("gz") ? "echo '' | gzip >" : "touch"

    """
    ${create_cmd} ${prefix}.${out_suffix}
    """
}
