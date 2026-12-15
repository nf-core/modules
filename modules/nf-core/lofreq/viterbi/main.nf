// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LOFREQ_VITERBI {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        lofreq_viterbi_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = lofreq_viterbi_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    """
    lofreq \\
        viterbi \\
        ${args} \\
        -ref ${fasta} \\
        ${bam} |
        samtools sort \\
            ${args2} \\
            -T ${prefix} \\
            --threads ${task.cpus} \\
            -o ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
