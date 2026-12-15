// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_MPILEUP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        index: Path?,
        intervals: Path?,
        fasta: Path?,
        fai: Path?,
        samtools_mpileup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        mpileup: file("*.mpileup.gz"),
    )

    script:
    def args = samtools_mpileup_args ?: ''
    def prefix = output_prefix ?: id
    def fasta_cmd = fasta ? "--fasta-ref ${fasta}" : ""
    def intervals_cmd = intervals ? "-l ${intervals}" : ""
    """
    samtools mpileup \\
        ${fasta_cmd} \\
        --output ${prefix}.mpileup \\
        ${args} \\
        ${intervals_cmd} \\
        ${input}
    bgzip ${prefix}.mpileup
    """

    stub:
    def prefix = output_prefix ?: id
    def bgzip_command = "echo | bgzip -c > ${prefix}.mpileup.gz"
    """
    ${bgzip_command}
    """
}
