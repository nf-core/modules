// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_REBLOCKGVCF {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        gvcf: Path,
        tbi: Path,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        dbsnp: Path?,
        dbsnp_tbi: Path?,
        gatk4_reblockgvcf_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: tuple(file("*.rb.g.vcf.gz"), file("*.tbi"))
    )

    script:
    def args = gatk4_reblockgvcf_args ?: ''
    def prefix = output_prefix ?: id
    def dbsnp_command = dbsnp ? "--dbsnp ${dbsnp}" : ""
    def interval_command = intervals ? "--intervals ${intervals}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK ReblockGVCF] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        ReblockGVCF \\
        --variant ${gvcf} \\
        --output ${prefix}.rb.g.vcf.gz \\
        --reference ${fasta} \\
        ${dbsnp_command} \\
        ${interval_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.rb.g.vcf.gz
    touch ${prefix}.rb.g.vcf.gz.tbi
    """
}
