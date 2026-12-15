// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process AGRVATE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        agrvate_args: String?
    )

    output:
    record(
        id: id,
        summary: file("${fasta.baseName}-results/${fasta.baseName}-summary.tab"),
        results_dir: file("${fasta.baseName}-results"),
    )

    script:
    """
    agrvate \\
        ${agrvate_args ?: ''} \\
        -i ${fasta}
    """

    stub:
    """
    mkdir ${fasta.baseName}-results
    touch ${fasta.baseName}-results/${fasta.baseName}-summary.tab
    """
}
