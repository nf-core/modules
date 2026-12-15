// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process IVAR_CONSENSUS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fasta: Path,
        save_mpileup: Boolean,
        ivar_consensus_args: String?,
        samtools_mpileup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        fasta: file("*.fa"),
        qual: file("*.qual.txt"),
        mpileup: file("*.mpileup", optional: true),
    )

    script:
    def args = ivar_consensus_args ?: ''
    def args2 = samtools_mpileup_args ?: ''
    def prefix = output_prefix ?: id
    def mpileup_cmd = save_mpileup ? "| tee ${prefix}.mpileup" : ""
    """
    samtools \\
        mpileup \\
        --reference ${fasta} \\
        ${args2} \\
        ${bam} \\
        ${mpileup_cmd} \\
        | ivar \\
            consensus \\
            ${args} \\
            -p ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    def touch_mpileup = save_mpileup ? "touch ${prefix}.mpileup" : ''
    """
    touch ${prefix}.fa
    touch ${prefix}.qual.txt
    ${touch_mpileup}
    """
}
