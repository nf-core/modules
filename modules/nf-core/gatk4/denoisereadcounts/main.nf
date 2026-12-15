// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_DENOISEREADCOUNTS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        counts: Path,
        pon: Path,
        gatk4_denoisereadcounts_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        standardized: file("*_standardizedCR.tsv"),
        denoised: file("*_denoisedCR.tsv"),
    )

    script:
    def args = gatk4_denoisereadcounts_args ?: ''
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK DenoiseReadCounts] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 8).intdiv(10)
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        DenoiseReadCounts \\
        ${args} \\
        --tmp-dir . \\
        --input ${counts} \\
        --count-panel-of-normals ${pon} \\
        --standardized-copy-ratios ${prefix}_standardizedCR.tsv \\
        --denoised-copy-ratios ${prefix}_denoisedCR.tsv
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_standardizedCR.tsv
    touch ${prefix}_denoisedCR.tsv
    """
}
