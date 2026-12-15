// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4SPARK_MARKDUPLICATES {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    // Spark's native UnixLoginModule fails to resolve a username for the container's UID
    // (LoginException "invalid null input" for name), because the container's own /etc/passwd
    // has no entry for the host UID that docker.runOptions maps it to. Bind-mounting the
    // host's /etc/passwd/group (which do have that entry) fixes the native lookup.
    containerOptions '-v /etc/passwd:/etc/passwd:ro -v /etc/group:/etc/group:ro'

    input:
    record(
        id: String,
        bam: List<Path>,
        fasta: Path,
        fasta_fai: Path,
        dict: Path,
        gatk4spark_markduplicates_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        output: file("${prefix}"),
        bam_index: file("${prefix}.bai", optional: true),
        metrics: file("*.metrics", optional: true)
    )

    script:
    def args = gatk4spark_markduplicates_args ?: ''
    prefix = output_prefix ?: "${id}.bam"
    def input_list = bam.collect { bam_ -> "--input ${bam_}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK MarkDuplicatesSpark] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        MarkDuplicatesSpark \\
        ${input_list} \\
        --output ${prefix} \\
        --reference ${fasta} \\
        --spark-master local[${task.cpus}] \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}.bam"
    """
    touch ${prefix}
    touch ${prefix}.bai
    touch ${prefix}.metrics
    """
}
