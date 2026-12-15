// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PICARD_POSITIONBASEDDOWNSAMPLESAM {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        fraction: Float,
        picard_positionbaseddownsamplesam_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.ds*.bam"),
        bai: file("*.ds*.bai", optional: true),
        num_reads: env("ACTUAL_NUM_READS"),
    )

    script:
    def args = picard_positionbaseddownsamplesam_args ?: ''
    def prefix = output_prefix ?: id
    def avail_mem = 3
    if (!task.memory) {
        log.info('[Picard PositionBasedDownsampleSam] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = task.memory.toGiga()
    }
    """
    picard \\
        -Xmx${avail_mem}g \\
        PositionBasedDownsampleSam \\
        ${args} \\
        --CREATE_INDEX \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.ds.bam \\
        --FRACTION ${fraction} 2> tool_stderr

    ACTUAL_NUM_READS=\$(tail -n 10 tool_stderr | grep Kept | sed -E 's/.*Kept ([0-9]+) out of.*/\\1/')
    mv "${prefix}.ds.bam" "${prefix}.ds\${ACTUAL_NUM_READS}.bam"
    mv "${prefix}.ds.bai" "${prefix}.ds\${ACTUAL_NUM_READS}.bai"
    """

    stub:
    def prefix = output_prefix ?: id
    """
    ACTUAL_NUM_READS=10
    touch ${prefix}.ds10.bam
    touch ${prefix}.ds10.bam.bai
    """
}
