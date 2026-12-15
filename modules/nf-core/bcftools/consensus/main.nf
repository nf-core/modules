// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BCFTOOLS_CONSENSUS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        fasta: Path,
        mask: Path?,
        bcftools_consensus_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file('*.fa'),
    )

    script:
    def args = bcftools_consensus_args ?: ''
    def prefix = output_prefix ?: id
    def masking = mask ? "-m ${mask}" : ""
    """
    cat ${fasta} \\
        | bcftools \\
            consensus \\
            ${vcf} \\
            ${masking} \\
            ${args} \\
            > ${prefix}.fa
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.fa
    """
}
