// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PASTY {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        pasty_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("${prefix}.tsv"),
        blast: file("${prefix}.blastn.tsv"),
        details: file("${prefix}.details.tsv"),
    )

    script:
    def args = pasty_args ?: ''
    prefix = output_prefix ?: id
    """
    pasty \\
        ${args} \\
        --prefix ${prefix} \\
        --assembly ${fasta}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.tsv
    touch ${prefix}.blastn.tsv
    touch ${prefix}.details.tsv
    """
}
