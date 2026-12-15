// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISCUIT_BLASTER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: List<Path>,
        fasta: Path,
        index: Path,
        biscuit_biscuitblaster_args: String?,
        samblaster_args: String?,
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
    def prefix = output_prefix ?: id
    def args = biscuit_biscuitblaster_args ?: ''
    def args2 = samblaster_args ?: ''
    def args3 = samtools_args ?: ''
    def biscuit_cpus_raw = (task.cpus * 9).intdiv(10)
    def biscuit_cpus = biscuit_cpus_raw > 1 ? biscuit_cpus_raw : 1
    def samtools_cpus = (task.cpus - biscuit_cpus < 1) ? biscuit_cpus : (task.cpus - biscuit_cpus)
    """
    ln -sf \$(readlink ${fasta}) ${index}/${fasta}

    biscuit align \\
        -@ ${biscuit_cpus} \\
        ${args} \\
        ${index}/${fasta}\\
        ${reads.join(' ')} \\
        | samblaster ${args2} \\
        | samtools sort \\
            -@ ${samtools_cpus} \\
            ${args3} \\
            --write-index \\
            -o ${prefix}.bam -O BAM -

    samtools index ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.bai
    """
}
