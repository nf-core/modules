// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK_UNIFIEDGENOTYPER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        dict: Path,
        intervals: Path?,
        contamination: Path?,
        dbsnp: Path?,
        comp: Path?,
        gatk_unifiedgenotyper_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz")
    )

    script:
    def args = gatk_unifiedgenotyper_args ?: ''
    def prefix = output_prefix ?: id
    def contamination_file = contamination ? "-contaminationFile ${contamination}" : ""
    def dbsnp_file = dbsnp ? "--dbsnp ${dbsnp}" : ""
    def comp_file = comp ? "--comp ${comp}" : ""
    def intervals_file = intervals ? "--intervals ${intervals}" : ""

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
        -nt ${task.cpus} \\
        -T UnifiedGenotyper \\
        -I ${bam} \\
        -R ${fasta} \\
        ${contamination_file} \\
        ${dbsnp_file} \\
        ${comp_file} \\
        ${intervals_file} \\
        -o ${prefix}.vcf \\
        ${args}

    bgzip ${prefix}.vcf

    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | bgzip -c > ${prefix}.vcf.gz

    """
}
