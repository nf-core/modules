// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MASHTREE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        seqs: List<Path>,
        mashtree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tree: file("*.dnd"),
        matrix: file("*.tsv"),
    )

    script:
    def args = mashtree_args ?: ''
    def prefix = output_prefix ?: id
    """
    mashtree \\
        ${args} \\
        --numcpus ${task.cpus} \\
        --outmatrix ${prefix}.tsv \\
        --outtree ${prefix}.dnd \\
        ${seqs.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.dnd
    touch ${prefix}.tsv
    """
}
