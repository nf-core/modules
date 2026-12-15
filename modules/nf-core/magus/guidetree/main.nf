// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MAGUS_GUIDETREE {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        magus_guidetree_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tree: file("*.tree"),
    )

    script:
    def args = magus_guidetree_args ?: ''
    def prefix = output_prefix ?: id
    """
    magus \\
        -np ${task.cpus} \\
        -i ${fasta} \\
        -o ${prefix}.tree \\
        --onlyguidetree TRUE \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.tree
    """
}
