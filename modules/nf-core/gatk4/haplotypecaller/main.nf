// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_HAPLOTYPECALLER {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        intervals: Path?,
        dragstr_model: Path?,
        fasta: Path,
        fai: Path,
        dict: Path,
        dbsnp: Path?,
        dbsnp_tbi: Path?,
        gatk4_haplotypecaller_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        tbi: file("${prefix}.vcf.gz.tbi", optional: true),
        bam: file("*.realigned.bam", optional: true),
        bai: file("*.realigned.bai", optional: true),
    )

    script:
    def args = gatk4_haplotypecaller_args ?: ''
    prefix = output_prefix ?: id
    def dbsnp_command = dbsnp ? "--dbsnp ${dbsnp}" : ""
    def interval_command = intervals ? "--intervals ${intervals}" : ""
    def dragstr_command = dragstr_model ? "--dragstr-params-path ${dragstr_model}" : ""
    def bamout_command = args.contains("--bam-writer-type") ? "--bam-output ${prefix.replaceAll('.g\\s*$', '')}.realigned.bam" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK HaplotypeCaller] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        HaplotypeCaller \\
        --input ${input} \\
        --output ${prefix}.vcf.gz \\
        --reference ${fasta} \\
        --native-pair-hmm-threads ${task.cpus} \\
        ${dbsnp_command} \\
        ${interval_command} \\
        ${dragstr_command} \\
        ${bamout_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def args = gatk4_haplotypecaller_args ?: ''
    prefix = output_prefix ?: id
    def bamout_command = args.contains("--bam-writer-type") ? "--bam-output ${prefix.replaceAll('.g\\s*$', '')}.realigned.bam" : ""

    def stub_realigned_bam = bamout_command ? "touch ${prefix.replaceAll('.g\\s*$', '')}.realigned.bam ${prefix.replaceAll('.g\\s*$', '')}.realigned.bai" : ""
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    ${stub_realigned_bam}
    """
}
