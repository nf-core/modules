// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GEM3_GEM3MAPPER {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gem: Path,
        fastq: List<Path>,
        sort_bam: Boolean,
        gem3_gem3mapper_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = gem3_gem3mapper_args ?: ''
    def args2 = samtools_args ?: ''
    def prefix = output_prefix ?: id
    def samtools_command = sort_bam ? 'sort' : 'view'
    """
    gem-mapper \\
        -F 'SAM' \\
        -I ${gem} \\
        -i ${fastq.join(' ')} \\
        -t ${task.cpus} \\
        ${args} \\
        | samtools ${samtools_command} \\
        ${args2} \\
        -@ ${task.cpus} \\
        -o ${prefix}.bam \\
        -
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
