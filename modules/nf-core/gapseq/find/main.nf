// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GAPSEQ_FIND {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        db: Path?,
        gapseq_find_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        reactions: file("*-all-Reactions.tbl"),
        pathways: file("*-all-Pathways.tbl"),
        fna: file("*.fna", optional: true),
        log: file("*.log", optional: true),
    )

    script:
    def args = gapseq_find_args ?: ''
    def db_arg = db ? "-D ${db}" : ''
    """
    gapseq \\
        find \\
        -p all \
        -u all \
        -b 200 \\
        -t Bacteria \
        -K ${task.cpus} \
        ${db_arg} \\
        ${args} \
        ${fasta}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}-all-Reactions.tbl
    touch ${prefix}-all-Pathways.tbl
    """
}
