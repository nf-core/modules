// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ANY2FASTA {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        sequence: Path,
        any2fasta_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fasta"),
    )

    script:
    def args = any2fasta_args ?: ''
    def prefix = output_prefix ?: id
    """
    any2fasta \\
        ${args} \\
        ${sequence} \\
        > ${prefix}.fasta
    """

    stub:
    def args = any2fasta_args ?: ''
    def prefix = output_prefix ?: id
    """
    echo ${args}
    touch ${prefix}.fasta
    """
}
