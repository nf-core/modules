// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_DEPTH {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        index: Path?,
        intervals: Path?,
        fasta: Path?,
        fai: Path?,
        samtools_depth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        tsv: file("*.tsv"),
    )

    script:
    def args = samtools_depth_args ?: ''
    def prefix = output_prefix ?: id
    def positions = intervals ? "-b ${intervals}" : ""
    def reference = fasta ? "--reference ${fasta}" : ""
    """
    # Note: --threads value represents *additional* CPUs to allocate (total CPUs = 1 + --threads).
    samtools \\
        depth \\
        --threads ${task.cpus - 1} \\
        ${args} \\
        ${positions} \\
        -o ${prefix}.tsv \\
        ${reference} \\
        ${bam}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.tsv
    """
}
