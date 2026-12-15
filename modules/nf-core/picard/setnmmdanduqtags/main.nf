// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_SETNMMDANDUQTAGS {
    tag id
    label 'process_low'
    label 'process_long'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        reference: Path,
        picard_setnmmdanduqtags_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bam, 'input/*'

    output:
    record(
        id: id,
        bam: file("*.bam"),
        bai: file("*.bai", optional: true),
    )

    script:
    def args = picard_setnmmdanduqtags_args ?: ''
    def prefix = output_prefix ?: id

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard SetNmMdAndUqTags] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        SetNmMdAndUqTags \\
        ${args} \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.bam \\
        --REFERENCE_SEQUENCE ${reference}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.bam
    touch ${prefix}.bai
    """
}
