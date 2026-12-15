// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_INDEX {
    tag "${fasta}"
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        biscuit_index_args: String?
    )

    stage:
    stageAs fasta, 'BiscuitIndex/'

    output:
    record(
        id: id,
        index: file("BiscuitIndex", type: 'dir'),
    )

    script:
    def args = biscuit_index_args ?: ''
    """
    biscuit \\
        index \\
        ${args} \\
        ${fasta}
    """

    stub:
    """
    touch ${fasta}.bis.amb
    touch ${fasta}.bis.ann
    touch ${fasta}.bis.pac
    touch ${fasta}.dau.bwt
    touch ${fasta}.dau.sa
    touch ${fasta}.par.bwt
    touch ${fasta}.par.sa
    """
}
