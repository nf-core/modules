// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CONCOCT_CUTUPFASTA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bed: Boolean,
        concoct_cutupfasta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
        bed: file("*.bed", optional: true),
    )

    script:
    def args = concoct_cutupfasta_args ?: ''
    def prefix = output_prefix ?: id
    def bedfile = bed ? "-b ${prefix}.bed" : ""
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    cut_up_fasta.py \\
        ${fasta} \\
        ${args} \\
        ${bedfile} \\
        > ${prefix}.fasta

    """

    stub:
    def prefix = output_prefix ?: id
    def touch_bed = bed ? "touch ${prefix}.bed" : ""
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.fasta
    ${touch_bed}

    """
}
