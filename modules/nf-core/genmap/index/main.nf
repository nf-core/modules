// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENMAP_INDEX {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        genmap_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        index: file(prefix),
    )

    script:
    def args = genmap_index_args ?: ''
    prefix = output_prefix ?: id

    """
    genmap \\
        index \\
        --fasta-file ${fasta} \\
        --index ${prefix} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id

    """
    touch ${prefix}
    """
}
