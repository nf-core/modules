// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process VRHYME_EXTRACTUNBINNED {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        membership: Path,
        fasta: Path,
        vrhyme_extractunbinned_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        unbinned_sequences: file("${prefix}.fasta"),
    )

    script:
    def args = vrhyme_extractunbinned_args ?: ''
    prefix = output_prefix ?: "${id}_unbinned_sequences"
    def fasta_input = "${fasta}".replaceAll(/\.gz$/, '')
    def gunzip = fasta.extension == "gz" ? "gunzip -c ${fasta} > ${fasta_input}" : ""
    def cleanup = fasta.extension == "gz" ? "rm ${fasta_input}" : ""
    if (fasta_input == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    ${gunzip}

    extract_unbinned_sequences.py \\
        -i ${membership} \\
        -f ${fasta_input} \\
        -o ${prefix}.fasta \\
        ${args}

    ${cleanup}
    """

    stub:
    prefix = output_prefix ?: "${id}_unbinned_sequences"
    def fasta_input = "${fasta}".replaceFirst(/\.gz$/, '')
    if (fasta_input == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.fasta
    """
}
