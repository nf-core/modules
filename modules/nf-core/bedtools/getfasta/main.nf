// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BEDTOOLS_GETFASTA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bed: Path,
        fasta: Path,
        bedtools_getfasta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fa"),
    )

    script:
    def args = bedtools_getfasta_args ?: ''
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    bedtools \\
        getfasta \\
        ${args} \\
        -fi ${fasta} \\
        -bed ${bed} \\
        -fo ${prefix}.fa
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fa") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.fa
    """
}
