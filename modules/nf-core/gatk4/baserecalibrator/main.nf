// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_BASERECALIBRATOR {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        known_sites: List<Path>,
        known_sites_tbi: Set<Path>,
        gatk4_baserecalibrator_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        table: file("*.table"),
    )

    script:
    def args = gatk4_baserecalibrator_args ?: ''
    def prefix = output_prefix ?: id
    def interval_command = intervals ? "--intervals ${intervals}" : ""
    def sites_command = known_sites.collect { vcf -> "--known-sites ${vcf}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK BaseRecalibrator] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        BaseRecalibrator  \\
        --input ${input} \\
        --output ${prefix}.table \\
        --reference ${fasta} \\
        ${interval_command} \\
        ${sites_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.table
    """
}
