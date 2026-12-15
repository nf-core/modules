// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BIOMFORMAT_CONVERT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        biom: Path,
        biomformat_convert_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        biom: file("*.biom", optional: true),
        txt: file("*.txt", optional: true),
    )

    script:
    def args = biomformat_convert_args ?: ''
    def prefix = output_prefix ?: id
    def output = args.contains("--to-tsv") ? "${prefix}.txt" : "${prefix}.biom"
    if (output == "${biom}") {
        error("ERROR: Input and output names are the same, set output_prefix")
    }
    """
    biom convert \\
        -i ${biom} \\
        -o ${output} \\
        ${args}
    """

    stub:
    def args = biomformat_convert_args ?: ''
    def prefix = output_prefix ?: id
    def output = args.contains("--to-tsv") ? "${prefix}.txt" : "${prefix}.biom"
    if (output == "${biom}") {
        error("ERROR: Input and output names are the same, set output_prefix")
    }
    """
    touch ${output}
    """
}
