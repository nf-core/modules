// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_SPLITINTERVALS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        intervals: Path,
        fasta: Path?,
        fai: Path,
        dict: Path,
        gatk4_splitintervals_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        split_intervals: files("**.interval_list"),
    )

    script:
    def args = gatk4_splitintervals_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK SplitIntervals] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        SplitIntervals \\
        --output ${prefix} \\
        --intervals ${intervals} \\
        ${reference} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    mkdir ${prefix}
    touch ${prefix}/0000-scattered.interval_list
    touch ${prefix}/0001-scattered.interval_list
    """
}
