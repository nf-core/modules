// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process KMA_INDEX {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        kma_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file("kmaindex", type: 'dir'),
    )

    script:
    def prefix = output_prefix ?: fasta.baseName
    def args = kma_index_args ?: ''
    """
    mkdir kmaindex
    kma \\
        index \\
        -i ${fasta} \\
        -o kmaindex/${prefix} \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: fasta.baseName
    """
    mkdir kmaindex

    touch kmaindex/${prefix}.comp.b
    touch kmaindex/${prefix}.length.b
    touch kmaindex/${prefix}.name
    touch kmaindex/${prefix}.seq.b
    """
}
