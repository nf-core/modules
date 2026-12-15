// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_UNMARKDUPLICATES {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        gatk4_unmarkduplicates_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        bai: file("${prefix}.bai"),
    )

    script:
    def args = gatk4_unmarkduplicates_args ?: ''
    prefix = output_prefix ?: "${id}_UnmarkDuplicates"
    def input_list = bam.collect { bam_ -> "--input ${bam_}" }.join(' ')
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK UnmarkDuplicates] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        UnmarkDuplicates \\
        ${input_list} \\
        --output ${prefix}.bam \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_UnmarkDuplicates"
    """
    touch ${prefix}.bam
    touch ${prefix}.bai
    """
}
