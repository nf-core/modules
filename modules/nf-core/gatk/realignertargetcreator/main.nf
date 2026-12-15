// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK_REALIGNERTARGETCREATOR {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        dict: Path,
        known_vcf: Path?,
        gatk_realignertargetcreator_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        intervals: file("*.intervals")
    )

    script:
    def args = gatk_realignertargetcreator_args ?: ''
    def prefix = output_prefix ?: id
    def known = known_vcf ? "-known ${known_vcf}" : ""
    if ("${bam}" == "${prefix}.bam") {
        error('Input and output names are the same, use "output_prefix" to disambiguate!')
    }

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK RealignerTargetCreator] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    """
    gatk3 \\
        -Xmx${avail_mem}M \\
        -T RealignerTargetCreator \\
        -nt ${task.cpus} \\
        -I ${bam} \\
        -R ${fasta} \\
        -o ${prefix}.intervals \\
        ${known} \\
        ${args}

    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.intervals
    """
}
