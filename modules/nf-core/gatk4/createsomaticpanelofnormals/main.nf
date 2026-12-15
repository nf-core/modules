// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_CREATESOMATICPANELOFNORMALS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        genomicsdb: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_createsomaticpanelofnormals_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        tbi: file("${prefix}.vcf.gz.tbi"),
    )

    script:
    def args = gatk4_createsomaticpanelofnormals_args ?: ''
    prefix = output_prefix ?: id
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK CreateSomaticPanelOfNormals] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CreateSomaticPanelOfNormals \\
        --variant gendb://${genomicsdb} \\
        --output ${prefix}.vcf.gz \\
        --reference ${fasta} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
