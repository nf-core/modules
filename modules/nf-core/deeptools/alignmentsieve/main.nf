// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_ALIGNMENTSIEVE {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        input_index: Path,
        deeptools_alignmentsieve_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*_as.bam"),
        logs: file("*_log.txt"),
    )

    script:
    def args = deeptools_alignmentsieve_args ?: ''
    def prefix = output_prefix ?: id
    """
    alignmentSieve \\
        ${args} \\
        -b ${input} \\
        -o ${prefix}_as.bam \\
        --filterMetrics ${prefix}_log.txt \\
        --numberOfProcessors ${task.cpus}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}_as.bam
    touch ${prefix}_log.txt
    """
}
