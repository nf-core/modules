// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_FILTERMUTECTCALLS {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        vcf_tbi: Path,
        stats: Path?,
        orientationbias: List<Path>?,
        segmentation: List<Path>?,
        table: List<Path>?,
        estimate: String?,
        fasta: Path,
        fai: Path,
        dict: Path,
        gatk4_filtermutectcalls_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        vcf: file("*.vcf.gz"),
        tbi: file("*.vcf.gz.tbi"),
        stats: file("*.filteringStats.tsv"),
    )

    script:
    def args = gatk4_filtermutectcalls_args ?: ''
    def prefix = output_prefix ?: id

    def orientationbias_command = orientationbias ? orientationbias.collect { orientationbias_ -> "--orientation-bias-artifact-priors ${orientationbias_}" }.join(' ') : ''
    def segmentation_command = segmentation ? segmentation.collect { segmentation_ -> "--tumor-segmentation ${segmentation_}" }.join(' ') : ''
    def estimate_command = estimate ? " --contamination-estimate ${estimate} " : ''
    def stats_command = stats ? " --stats ${stats} " : ''
    def table_command = table ? table.collect { table_ -> "--contamination-table ${table_}" }.join(' ') : ''

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK FilterMutectCalls] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        FilterMutectCalls \\
        --variant ${vcf} \\
        --output ${prefix}.vcf.gz \\
        --reference ${fasta} \\
        ${stats_command} \\
        ${orientationbias_command} \\
        ${segmentation_command} \\
        ${estimate_command} \\
        ${table_command} \\
        --tmp-dir . \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.vcf.gz.filteringStats.tsv
    """
}
