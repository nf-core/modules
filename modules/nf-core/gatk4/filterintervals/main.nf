// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_FILTERINTERVALS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: Path,
        read_counts: List<Path>,
        annotated_intervals: Path?,
        gatk4_filterintervals_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        interval_list: file("*.interval_list"),
    )

    script:
    def args = gatk4_filterintervals_args ?: ''
    def prefix = output_prefix ?: id
    def annotated_command = annotated_intervals ? "--annotated-intervals ${annotated_intervals}" : ""
    def read_counts_command = read_counts ? read_counts.collect { count -> "--input ${count}" }.join(" ") : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK FilterIntervals] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        FilterIntervals \\
        ${annotated_command} \\
        ${read_counts_command} \\
        --intervals ${intervals} \\
        --output ${prefix}.interval_list \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.interval_list
    """
}
