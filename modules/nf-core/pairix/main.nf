// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PAIRIX {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pair: Path,
        pairix_args: String?
    )

    output:
    record(
        id: id,
        index: tuple(file(pair.name), file("*.px2")),
    )

    script:
    def args = pairix_args ?: ''
    """
    pairix \\
        ${args} \\
        ${pair}
    """

    stub:
    """
    touch ${pair}.px2
    """
}
