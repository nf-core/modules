// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RIBOTRICER_PREPAREORFS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        gtf: Path,
        ribotricer_prepareorfs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        candidate_orfs: file("*_candidate_orfs.tsv"),
    )

    script:
    def args = ribotricer_prepareorfs_args ?: ''
    def prefix = output_prefix ?: id

    """
    ribotricer prepare-orfs \\
        --gtf ${gtf} \\
        --fasta ${fasta} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_candidate_orfs.tsv
    """
}
