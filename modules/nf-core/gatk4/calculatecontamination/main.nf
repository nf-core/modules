// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CALCULATECONTAMINATION {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        pileup: Path,
        matched: Path?,
        gatk4_calculatecontamination_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        contamination: file('*.contamination.table'),
        segmentation: file('*.segmentation.table', optional: true),
    )

    script:
    def args = gatk4_calculatecontamination_args ?: ''
    def prefix = output_prefix ?: id
    def matched_command = matched ? "--matched-normal ${matched}" : ''

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK CalculateContamination] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CalculateContamination \\
        --input ${pileup} \\
        --output ${prefix}.contamination.table \\
        ${matched_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.contamination.table
    touch ${prefix}.segmentation.table
    """
}
