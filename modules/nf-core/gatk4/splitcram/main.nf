// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process GATK4_SPLITCRAM {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        cram: Path,
        gatk4_splitcram_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        split_crams: files("*.cram")
    )

    script:
    def args = gatk4_splitcram_args ?: ''
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK SplitCRAM] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        SplitCRAM \\
        ${args} \\
        --input ${cram} \\
        --output ${prefix}.%04d.cram \\
        --tmp-dir .
    """

    stub:
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[GATK SplitCRAM] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    touch ${prefix}.0000.cram
    """
}
