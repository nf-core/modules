// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_MERGEVCFS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: List<Path>,
        dict: Path?,
        gatk4_mergevcfs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file('*.vcf.gz'),
        tbi: file("*.tbi"),
    )

    script:
    def args = gatk4_mergevcfs_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = vcf.collect { vcf_ -> "--INPUT ${vcf_}" }.join(' ')
    def reference_command = dict ? "--SEQUENCE_DICTIONARY ${dict}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK MergeVcfs] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        MergeVcfs \\
        ${input_list} \\
        --OUTPUT ${prefix}.vcf.gz \\
        ${reference_command} \\
        --TMP_DIR . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
