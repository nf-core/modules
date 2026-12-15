// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTK_HISTEX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        histogram: Path,
        fastk_histex_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        hist: file("*.hist.txt"),
    )

    script:
    def args = fastk_histex_args ?: ''
    def prefix = output_prefix ?: id
    """
    Histex \\
        ${args} \\
        ${histogram} \\
        > ${prefix}.hist.txt
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.hist.txt
    """
}
