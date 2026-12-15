// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRIMER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input_table: Path,
        sample_metadata: Path?,
        config: Path?,
        grimer_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        report: file("*.html"),
    )

    script:
    def args = grimer_args ?: ''
    def prefix = output_prefix ?: id
    def m_arg = sample_metadata ? "-m ${sample_metadata}" : ''
    def c_arg = config ? "-c ${config}" : ''
    """
    grimer \\
        -i ${input_table} \\
        ${m_arg} \\
        ${c_arg} \\
        -o ${prefix}.html \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.html
    """
}
