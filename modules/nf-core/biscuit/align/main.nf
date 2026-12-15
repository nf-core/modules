// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_ALIGN {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fasta: Path,
        index: Path,
        biscuit_align_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai"),
    )

    script:
    def args = biscuit_align_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def biscuit_cpus_scaled = (task.cpus * 9).intdiv(10)
    def biscuit_cpus = biscuit_cpus_scaled > 1 ? biscuit_cpus_scaled : 1
    def samtools_cpus = (task.cpus - biscuit_cpus < 1) ? biscuit_cpus : (task.cpus - biscuit_cpus)
    """
    ln -sf \$(readlink ${fasta}) ${index}/${fasta}

    biscuit align \\
        ${args} \\
        -@ ${biscuit_cpus} \\
        ${index}/${fasta} \\
        ${reads.join(' ')} \\
        | samtools sort ${args2} --threads ${samtools_cpus} --write-index -o ${prefix}.bam -O BAM -

    samtools index ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.bai
    """
}
