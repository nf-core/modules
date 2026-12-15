// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_DEDUPLICATE {
    tag id
    label 'process_high'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        bismark_deduplicate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.deduplicated.bam"),
        report: file("*.deduplication_report.txt"),
    )

    script:
    def args = bismark_deduplicate_args ?: ''
    // BGZF decode/encode threads; gains stop at 8
    def parallel = args.contains('--parallel') ? '' : "--parallel ${Math.min(task.cpus, 8)}"
    def seqtype = single_end ? '-s' : '-p'
    """
    deduplicate_bismark \\
        ${args} ${parallel} \\
        ${seqtype} \\
        --bam ${bam}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.deduplicated.bam
    touch ${prefix}.deduplication_report.txt
    """
}
