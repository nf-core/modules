// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GENIN2 {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        genin2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = genin2_args ?: ''
    prefix = output_prefix ?: id
    """
    genin2 \\
        ${args} \\
        -o ${prefix}.tsv \\
        ${fasta}
    """

    stub:
    def args = genin2_args ?: ''
    prefix = output_prefix ?: id
    """
    echo ${args}

    touch ${prefix}.tsv
    """
}
