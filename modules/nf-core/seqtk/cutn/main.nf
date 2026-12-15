// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_CUTN {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        seqtk_cutn_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bed: file("*.bed"),
    )

    script:
    def args = seqtk_cutn_args ?: ''
    def prefix = output_prefix ?: id

    """
    seqtk \\
        cutN \\
        ${args} \\
        -g ${fasta} \\
        > ${prefix}.bed
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bed
    """
}
