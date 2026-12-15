// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BACPHLIP {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        bacphlip_args: String?
    )

    output:
    record(
        id: id,
        bacphlip_results: file("*.bacphlip"),
        hmmsearch_results: file("*.hmmsearch.tsv"),
    )

    script:
    """
    bacphlip \\
        -i ${fasta} \\
        ${bacphlip_args ?: ''}
    """

    stub:
    """
    touch ${fasta}.bacphlip
    touch ${fasta}.hmmsearch.tsv
    """
}
