// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process ULTRA_ALIGN {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        reads: Path,
        genome: Path,
        pickle: Set<Path>,
        db: Path,
        ultra_align_args: String?,
        samtools_sort_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = ultra_align_args ?: ''
    def args2 = samtools_sort_args ?: ''
    def prefix = output_prefix ?: id
    """
    uLTRA \\
        align \\
        --t ${task.cpus} \\
        --prefix ${prefix} \\
        --index ./ \\
        ${args} \\
        ${genome} \\
        ${reads} \\
        ./

    samtools \\
        sort \\
        --threads ${task.cpus} \\
        -o ${prefix}.bam \\
        -O BAM \\
        ${args2} \\
        ${prefix}.sam

    rm ${prefix}.sam
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
