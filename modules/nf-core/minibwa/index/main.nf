// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process MINIBWA_INDEX {
    tag "${fasta}"
    // NOTE minibwa builds an FM-index with libsais; peak memory scales with the reference size.
    memory 280.MB * (fasta.size() + 10000000 - 1).intdiv(10000000) * task.attempt

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        minibwa_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("minibwa", type: 'dir'),
    )

    script:
    def prefix = output_prefix ?: "${fasta}"
    def args = minibwa_index_args ?: ''
    """
    mkdir minibwa
    minibwa \\
        index \\
        ${args} \\
        -t ${task.cpus} \\
        ${fasta} \\
        minibwa/${prefix}
    """

    stub:
    def prefix = output_prefix ?: "${fasta}"
    """
    mkdir minibwa
    touch minibwa/${prefix}.l2b
    touch minibwa/${prefix}.mbw
    """
}
