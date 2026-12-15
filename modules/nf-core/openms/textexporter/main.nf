// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process OPENMS_TEXTEXPORTER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_file: Path,
        openms_textexporter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
    )

    script:
    def args = openms_textexporter_args ?: ''
    prefix = output_prefix ?: id
    """
    TextExporter \\
        -in ${input_file} \\
        -out ${prefix}.tsv \\
        -threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    """
}
