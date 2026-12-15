// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_SPLITNCIGARREADS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path?,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_splitncigarreads_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file('*.bam'),
    )

    script:
    def args = gatk4_splitncigarreads_args ?: ''
    def prefix = output_prefix ?: id
    def interval_command = intervals ? "--intervals ${intervals}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK SplitNCigarReads] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        SplitNCigarReads \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --reference ${fasta} \\
        ${interval_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    touch ${prefix}.bam
    """
}
