// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_STATS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        fasta: Path?,
        fai: Path?,
        samtools_stats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.stats"),
    )

    script:
    def args = samtools_stats_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""
    """
    samtools \\
        stats \\
        ${args} \\
        --threads ${task.cpus} \\
        ${reference} \\
        ${input} \\
        > ${prefix}.stats
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.stats
    """
}
