// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4SPARK_APPLYBQSR {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    // Spark's native UnixLoginModule fails to resolve a username for the container's UID
    // (LoginException "invalid null input" for name), because the container's own /etc/passwd
    // has no entry for the host UID that docker.runOptions maps it to. Bind-mounting the
    // host's /etc/passwd/group (which do have that entry) fixes the native lookup.
    containerOptions '-v /etc/passwd:/etc/passwd:ro -v /etc/group:/etc/group:ro'

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        bqsr_table: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        output_suffix: String,
        gatk4spark_applybqsr_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam", optional: true),
        bai: file("${prefix}*bai", optional: true),
        cram: file("${prefix}.cram", optional: true)
    )

    script:
    def args = gatk4spark_applybqsr_args ?: ''
    prefix = output_prefix ?: id
    // suffix can only be bam or cram, cram being the sensible default
    def suffix = output_suffix == "bam" ? "bam" : "cram"
    def interval_command = intervals ? "--intervals ${intervals}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK ApplyBQSRSpark] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        ApplyBQSRSpark \\
        --input ${input} \\
        --output ${prefix}.${suffix} \\
        --reference ${fasta} \\
        --bqsr-recal-file ${bqsr_table} \\
        ${interval_command} \\
        --spark-master local[${task.cpus}] \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    def suffix = output_suffix == "bam" ? "bam" : "cram"
    """
    touch ${prefix}.${suffix}
    if [[ ${suffix} == bam ]]; then
        touch ${prefix}.${suffix}.bai
    fi
    """
}
