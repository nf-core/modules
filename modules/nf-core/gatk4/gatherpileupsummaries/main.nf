// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_GATHERPILEUPSUMMARIES {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pileup: List<Path>,
        dict: Path,
        gatk4_gatherpileupsummaries_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        table: file("*.pileups.table"),
    )

    script:
    def args = gatk4_gatherpileupsummaries_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = pileup.collect { pileup_ -> "--I ${pileup_}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK GatherPileupSummaries] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        GatherPileupSummaries \\
        ${input_list} \\
        --O ${prefix}.pileups.table \\
        --sequence-dictionary ${dict} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.pileups.table
    """
}
