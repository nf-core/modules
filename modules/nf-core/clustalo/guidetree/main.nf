// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process CLUSTALO_GUIDETREE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        clustalo_guidetree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tree: file("*.dnd"),
    )

    script:
    def args = clustalo_guidetree_args ?: ''
    def prefix = output_prefix ?: id
    """
    clustalo \\
        -i ${fasta} \\
        --guidetree-out ${prefix}.dnd \\
        --threads=${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.dnd
    """
}
