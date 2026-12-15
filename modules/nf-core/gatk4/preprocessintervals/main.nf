// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_PREPROCESSINTERVALS {
    tag "${fasta}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        fasta: Path,
        fai: Path,
        dict: Path,
        intervals: Path?,
        exclude_intervals: Path?,
        gatk4_preprocessintervals_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        interval_list: file("${prefix}.interval_list"),
    )

    script:
    def args = gatk4_preprocessintervals_args ?: ''
    prefix = output_prefix ?: id
    def include_command = intervals ? "--intervals ${intervals}" : ""
    def exclude_command = exclude_intervals ? "--exclude-intervals ${exclude_intervals}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK PreprocessIntervals] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }

    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        PreprocessIntervals \\
        ${include_command} \\
        ${exclude_command} \\
        --reference ${fasta} \\
        --output ${prefix}.interval_list \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.interval_list
    """
}
