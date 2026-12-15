// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_COMBINEGVCFS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: List<Path>,
        vcf_idx: Set<Path>,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_combinegvcfs_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        combined_gvcf: file("*.combined.g.vcf.gz"),
    )

    script:
    def args = gatk4_combinegvcfs_args ?: ''
    def prefix = output_prefix ?: id
    def input_list = vcf.collect { vcf_ -> "--variant ${vcf_}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK COMBINEGVCFS] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CombineGVCFs \\
        ${input_list} \\
        --output ${prefix}.combined.g.vcf.gz \\
        --reference ${fasta} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.combined.g.vcf.gz
    """
}
