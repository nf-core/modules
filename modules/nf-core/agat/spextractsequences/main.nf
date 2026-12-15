// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGAT_SPEXTRACTSEQUENCES {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gxf: Path,
        fasta: Path,
        config: Path?,
        agat_spextractsequences_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
    )

    script:
    def args = agat_spextractsequences_args ?: ''
    def prefix = output_prefix ?: id
    def config_arg = config ? "-c ${config}" : ''
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    agat_sp_extract_sequences.pl \\
        ${args} \\
        -g ${gxf} \\
        -f ${fasta} \\
        ${config_arg} \\
        -o ${prefix}.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.fasta
    """
}
