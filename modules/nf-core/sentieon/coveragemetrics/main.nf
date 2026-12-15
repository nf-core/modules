// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SENTIEON_COVERAGEMETRICS {
    tag id
    label 'process_medium'
    label 'sentieon'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: List<Path>,
        bai: List<Path>,
        interval: Path?,
        fasta: Path,
        fai: Path,
        gene_list: Path?,
        sentieon_coveragemetrics_args: String?,
        sentieon_coveragemetrics_args2: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        per_locus: file(prefix, optional: true),
        sample_summary: file("${prefix}.${partitions_output}_summary", optional: true),
        statistics: file("${prefix}.${partitions_output}_interval_statistics", optional: true),
        coverage_counts: file("${prefix}.${partitions_output}_cumulative_coverage_counts", optional: true),
        coverage_proportions: file("${prefix}.${partitions_output}_cumulative_coverage_proportions", optional: true),
        interval_summary: file("${prefix}.${partitions_output}_interval_summary", optional: true),
    )

    script:
    def args = sentieon_coveragemetrics_args ?: ''
    def args2 = sentieon_coveragemetrics_args2 ?: ''
    prefix = output_prefix ?: id
    def input = bam.toSorted().collect { in -> "-i ${in}" }.join(' ')
    def interval_cmd = interval ? "--interval ${interval}" : ""
    def gene_list_cmd = gene_list ? "--gene_list ${gene_list}" : ""
    // Glob that matches any version of 'sample_library_platform_center'.
    partitions_output = "{sample,}{_library,}{_platform,}{_center,}{_readgroup,}"
    """
    sentieon \\
        driver \\
        -t ${task.cpus} \\
        -r ${fasta} \\
        ${interval_cmd} \\
        ${gene_list_cmd} \\
        ${input} \\
        ${args} \\
        --algo CoverageMetrics \\
        ${args2} \\
        ${prefix}
    """

    stub:
    prefix = output_prefix ?: id
    // Glob that matches any version of 'sample_library_platform_center'.
    partitions_output = "{sample,}{_library,}{_platform,}{_center,}{_readgroup,}"
    """
    touch ${prefix}
    touch ${prefix}.sample_summary
    touch ${prefix}.sample_interval_statistics
    touch ${prefix}.sample_cumulative_coverage_counts
    touch ${prefix}.sample_cumulative_coverage_proportions
    touch ${prefix}.sample_interval_summary
    """
}
