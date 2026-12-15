// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_FASTQTOSAM {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        reads: List<Path>,
        gatk4_fastqtosam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = gatk4_fastqtosam_args ?: ''
    def prefix = output_prefix ?: id
    def reads_command = single_end ? "--FASTQ ${reads.join(' ')}" : "--FASTQ ${reads[0]} --FASTQ2 ${reads[1]}"

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK FastqToSam] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        FastqToSam \\
        ${reads_command} \\
        --OUTPUT ${prefix}.bam \\
        --SAMPLE_NAME ${prefix} \\
        --TMP_DIR . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    """
}
