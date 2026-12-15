// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_FILTERVARIANTTRANCHES {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        intervals: Path?,
        resources: List<Path>,
        resources_index: Set<Path>,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_filtervarianttranches_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
    )

    script:
    def args = gatk4_filtervarianttranches_args ?: ''
    def prefix = output_prefix ?: id
    def resource_list = resources.collect { resource -> "--resource ${resource}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK FilterVariantTranches] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        FilterVariantTranches \\
        --variant ${vcf} \\
        ${resource_list} \\
        --output ${prefix}.filtered.vcf.gz \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id

    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
