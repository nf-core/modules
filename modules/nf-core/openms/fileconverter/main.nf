// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_FILECONVERTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_file: Path,
        out_type: String,
        openms_fileconverter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        converted: file("${prefix}.${out_type}"),
    )

    script:
    def args = openms_fileconverter_args ?: ''
    prefix = output_prefix ?: id
    """
    FileConverter \\
        -in ${input_file} \\
        -out ${prefix}.${out_type} \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.${out_type}
    """
}
