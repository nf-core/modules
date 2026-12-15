// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_MASKFASTA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        fasta: Path,
        bedtools_maskfasta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fa"),
    )

    script:
    def prefix = output_prefix ?: id
    """
    bedtools \\
        maskfasta \\
        ${bedtools_maskfasta_args ?: ''} \\
        -fi ${fasta} \\
        -bed ${bed} \\
        -fo ${prefix}.fa
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fa
    """
}
