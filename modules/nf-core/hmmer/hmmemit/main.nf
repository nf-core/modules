// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process HMMER_HMMEMIT {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        hmm: Path,
        hmmer_hmmemit_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("${prefix}.fasta"),
    )

    script:
    def args = hmmer_hmmemit_args ?: ''
    prefix = output_prefix ?: id
    """
    hmmemit \\
        ${args} \\
        -o ${prefix}.fasta \\
        ${hmm}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.fasta
    """
}
