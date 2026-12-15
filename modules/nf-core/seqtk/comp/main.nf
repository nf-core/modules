// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SEQTK_COMP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fastx: List<Path>,
        seqtk_comp_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        seqtk_stats: file("*.seqtk_stats.tsv"),
    )

    script:
    def args = seqtk_comp_args ?: ''
    def prefix = output_prefix ?: id

    """
    seqtk comp \\
        ${args} \\
        ${fastx.join(' ')} > ${prefix}.seqtk_stats.tsv
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" > ${prefix}.seqtk_stats.tsv
    """
}
