// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process DEEPTOOLS_PLOTFINGERPRINT {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bams: List<Path>,
        bais: Set<Path>,
        fragment_size: Integer?,
        deeptools_plotfingerprint_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        pdf: file("*.pdf"),
        matrix: file("*.raw.txt"),
        metrics: file("*.qcmetrics.txt"),
    )

    script:
    def args = deeptools_plotfingerprint_args ?: ''
    def prefix = output_prefix ?: id
    def extend = (single_end && fragment_size > 0) ? "--extendReads ${fragment_size}" : ''
    """
    plotFingerprint \\
        ${args} \\
        ${extend} \\
        --bamfiles ${bams.join(' ')} \\
        --plotFile ${prefix}.plotFingerprint.pdf \\
        --outRawCounts ${prefix}.plotFingerprint.raw.txt \\
        --outQualityMetrics ${prefix}.plotFingerprint.qcmetrics.txt \\
        --numberOfProcessors ${task.cpus}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.plotFingerprint.pdf
    touch ${prefix}.plotFingerprint.raw.txt
    touch ${prefix}.plotFingerprint.qcmetrics.txt
    """
}
