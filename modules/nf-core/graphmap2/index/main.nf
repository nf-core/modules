// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GRAPHMAP2_INDEX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        graphmap2_index_args: String?
    )

    output:
    record(
        id: id,
        index: file("*.gmidx"),
    )

    script:
    """
    graphmap2 \\
        align \\
        -t ${task.cpus} \\
        -I \\
        ${graphmap2_index_args ?: ''} \\
        -r ${fasta}
    """

    stub:
    """
    touch ${fasta}.gmidx
    """
}
