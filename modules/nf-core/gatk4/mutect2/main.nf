// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_MUTECT2 {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: List<Path>,
        input_index: List<Path>,
        intervals: Path?,
        fasta: Path,
        fai: Path,
        gzi: Path?,
        dict: Path,
        alleles: Path?,
        alleles_tbi: Path?,
        germline_resource: Path?,
        germline_resource_tbi: Path?,
        panel_of_normals: Path?,
        panel_of_normals_tbi: Path?,
        gatk4_mutect2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("${prefix}.vcf.gz"),
        stats: file("${prefix}.vcf.gz.stats"),
        tbi: file("${prefix}.vcf.gz.tbi"),
        f1r2: file("${prefix}.f1r2.tar.gz", optional: true),
    )

    script:
    def args = gatk4_mutect2_args ?: ''
    prefix = output_prefix ?: id
    def inputs = input.collect { vcf_ -> "--input ${vcf_}" }.join(" ")
    def interval_command = intervals ? "--intervals ${intervals}" : ""
    def pon_command = panel_of_normals ? "--panel-of-normals ${panel_of_normals}" : ""
    def gr_command = germline_resource ? "--germline-resource ${germline_resource}" : ""
    def a_command = alleles ? "--alleles ${alleles}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK Mutect2] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        Mutect2 \\
        ${inputs} \\
        --output ${prefix}.vcf.gz \\
        --reference ${fasta} \\
        ${pon_command} \\
        ${gr_command} \\
        ${a_command} \\
        ${interval_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.vcf.gz.stats
    echo "" | gzip > ${prefix}.f1r2.tar.gz
    """
}
