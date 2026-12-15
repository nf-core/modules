// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FAMSA_GUIDETREE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        famsa_guidetree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tree: file("*.dnd"),
    )

    script:
    def args = famsa_guidetree_args ?: ''
    def prefix = output_prefix ?: id
    """
    famsa -gt_export \\
        ${args} \\
        -t ${task.cpus} \\
        ${fasta} \\
        ${prefix}.dnd
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.dnd
    """
}
