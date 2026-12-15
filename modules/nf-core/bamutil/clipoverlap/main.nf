// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BAMUTIL_CLIPOVERLAP {
    tag id
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bamutil_clipoverlap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        stats_log: file("*.log", optional: true),
    )

    script:
    def args = bamutil_clipoverlap_args ?: ''
    def prefix = output_prefix ?: "${id}_clipoverlap"
    """
    bam \\
        clipOverlap \\
        --in ${bam} \\
        --out ${prefix}.bam \\
        --stats \\
        ${args} \\
        2> >( tee ${prefix}.log >&2 ) \\
        | tee ${prefix}.err
    """

    stub:
    def prefix = output_prefix ?: "${id}_clipoverlap"
    """
    touch ${prefix}.bam
    touch ${prefix}.log
    """
}
