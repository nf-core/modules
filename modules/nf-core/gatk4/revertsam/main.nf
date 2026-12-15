// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_REVERTSAM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        gatk4_revertsam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file('*.bam'),
    )

    script:
    def args = gatk4_revertsam_args ?: ''
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK RevertSam] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        RevertSam \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.reverted.bam \\
        --TMP_DIR . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.reverted.bam
    """
}
