// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_MODELSEGMENTS {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        counts: Path,
        gatk4_modelsegments_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        segmented: file("*.modelFinal.seg"),
    )

    script:
    def args = gatk4_modelsegments_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK ModelSegments] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        ModelSegments \\
        ${args} \\
        --tmp-dir . \\
        --denoised-copy-ratios ${counts} \\
        -O ./ \\
        --output-prefix ${prefix}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.modelFinal.seg
    """
}
