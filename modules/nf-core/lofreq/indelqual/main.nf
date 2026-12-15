// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process LOFREQ_INDELQUAL {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        lofreq_indelqual_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = lofreq_indelqual_args ?: ''
    def prefix = output_prefix ?: id
    """
    lofreq indelqual \\
        ${args} \\
        -f ${fasta} \\
        -o ${prefix}.bam \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
