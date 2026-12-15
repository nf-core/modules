// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EMBOSS_CONS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        emboss_cons_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        consensus: file("*.fa"),
    )

    script:
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fa") {
        error("Input and output names are the same, set output_prefix to disambiguate!")
    }
    """
    cons \\
        ${emboss_cons_args ?: ''} \\
        -name ${prefix} \\
        -sequence ${fasta} \\
        -outseq ${prefix}.fa

    """

    stub:
    def prefix = output_prefix ?: id
    if ("${fasta}" == "${prefix}.fa") {
        error("Input and output names are the same, set output_prefix to disambiguate!")
    }
    """
    touch ${prefix}.fa

    """
}
