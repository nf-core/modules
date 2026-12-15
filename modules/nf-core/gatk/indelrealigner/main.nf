// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK_INDELREALIGNER {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        intervals: Path,
        fasta: Path,
        fai: Path,
        dict: Path,
        known_vcf: Path?,
        gatk_indelrealigner_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: tuple(file("*.bam"), file("*.bai"))
    )

    script:
    def args = gatk_indelrealigner_args ?: ''
    def prefix = output_prefix ?: id
    def known = known_vcf ? "-known ${known_vcf}" : ""

    if ("${bam}" == "${prefix}.bam") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK IndelRealigner] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    """
    gatk3 \\
        -Xmx${avail_mem}M \\
        -T IndelRealigner \\
        -R ${fasta} \\
        -I ${bam} \\
        --targetIntervals ${intervals} \\
        ${known} \\
        -o ${prefix}.bam \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: id

    if ("${bam}" == "${prefix}.bam") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    if (!task.memory) {
        log.info('[GATK IndelRealigner] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.bam.bai

    """
}
