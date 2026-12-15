// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_GATHERBQSRREPORTS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        table: List<Path>,
        gatk4_gatherbqsrreports_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        table: file("*.table"),
    )

    script:
    def args = gatk4_gatherbqsrreports_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = table.collect { table_ -> "--input ${table_}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK GatherBQSRReports] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        GatherBQSRReports \\
        ${input_list} \\
        --output ${prefix}.table \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.table
    """
}
