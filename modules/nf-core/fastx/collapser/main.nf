// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FASTX_COLLAPSER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: Path,
        fastx_collapser_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}.fasta"),
    )

    script:
    def args = fastx_collapser_args ?: ''
    prefix = output_prefix ?: id
    """
    fastx_collapser \\
        ${args} \\
        -i ${fastx} \\
        -o ${prefix}.fasta
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.fasta
    """
}
