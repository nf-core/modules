// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MDUST {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        mdust_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
    )

    script:
    def args = mdust_args ?: ''
    def prefix = output_prefix ?: "${id}_mdust"
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    mdust \\
        ${fasta} \\
        ${args} \\
        > ${prefix}.fasta
    """

    stub:
    def prefix = output_prefix ?: "${id}_mdust"
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.fasta
    """
}
