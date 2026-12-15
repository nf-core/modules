// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_MERGEMUTECTSTATS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        stats: List<Path>,
        gatk4_mergemutectstats_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        stats: file("*.vcf.gz.stats"),
    )

    script:
    def args = gatk4_mergemutectstats_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = stats.collect { stats_ -> "--stats ${stats_}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK MergeMutectStats] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        MergeMutectStats \\
        ${input_list} \\
        --output ${prefix}.vcf.gz.stats \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.vcf.gz.stats
    """
}
