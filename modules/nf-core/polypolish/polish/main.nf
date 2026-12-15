// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process POLYPOLISH_POLISH {

    tag id
    label 'process_high_memory'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        sam: List<Path>,
        save_debug: Boolean?,
        polypolish_polish_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
        debug: file("*.txt", optional: true),
    )

    script:
    def args = polypolish_polish_args ?: ''
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fasta") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    def debug_mode = save_debug ? "--debug ${prefix}.txt" : ''

    """
    polypolish \\
        polish \\
        ${args} \\
        ${debug_mode} \\
        ${fasta} \\
        ${sam.join(' ')} > ${prefix}.fasta
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_polished.fasta
    """
}
