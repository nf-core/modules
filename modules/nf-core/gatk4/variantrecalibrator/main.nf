// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_VARIANTRECALIBRATOR {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        vcf: Path,
        tbi: Path,
        resource_vcf: Set<Path>,
        resource_tbi: Set<Path>,
        fasta: Path?,
        fai: Path,
        dict: Path,
        labels: List<String>,
        gatk4_variantrecalibrator_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        recal: file("*.recal"),
        idx: file("*.idx"),
        tranches: file("*.tranches"),
        plots: file("*plots.R", optional: true),
    )

    script:
    def args = gatk4_variantrecalibrator_args ?: ''
    def prefix = output_prefix ?: id
    def reference_command = fasta ? "--reference ${fasta} " : ''
    def labels_command = labels.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK VariantRecalibrator] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        VariantRecalibrator \\
        --variant ${vcf} \\
        --output ${prefix}.recal \\
        --tranches-file ${prefix}.tranches \\
        ${reference_command} \\
        --tmp-dir . \\
        ${labels_command} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: id
    """
    touch ${prefix}.recal
    touch ${prefix}.idx
    touch ${prefix}.tranches
    touch ${prefix}plots.R
    """
}
