// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process EMBOSS_REVSEQ {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequences: Path,
        emboss_revseq_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        revseq: file("*.${sequences.name.replaceFirst(/.*\./, '')}"),
    )

    script:
    def args = emboss_revseq_args ?: ''
    def prefix = output_prefix ?: id
    def suffix = sequences.name.replaceFirst(/.*\./, '')
    def outfile = "${prefix}.rev.${suffix}"
    """
    revseq \\
        ${args} \\
        ${sequences} \\
        ${outfile}
    """

    stub:
    def prefix = output_prefix ?: id
    def suffix = sequences.name.replaceFirst(/.*\./, '')
    def outfile = "${prefix}.rev.${suffix}"
    """
    touch ${outfile}
    """
}
