// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_METHYLATIONEXTRACTOR {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path,
        index: Path,
        bismark_methylationextractor_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bedgraph: file("*.bedGraph.gz"),
        methylation_calls: files("*.txt.gz"),
        coverage: file("*.cov.gz"),
        report: file("*_splitting_report.txt"),
        mbias: file("*.M-bias.txt"),
    )

    script:
    def args = bismark_methylationextractor_args ?: ''
    def seqtype = single_end ? '-s' : '-p'
    """
    bismark_methylation_extractor \\
        ${bam} \\
        --bedGraph \\
        --counts \\
        --gzip \\
        --report \\
        ${seqtype} \\
        ${args}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    echo "" | gzip > ${prefix}.bedGraph.gz
    echo "" | gzip > ${prefix}.txt.gz
    echo "" | gzip > ${prefix}.cov.gz
    touch ${prefix}_splitting_report.txt
    touch ${prefix}.M-bias.txt
    """
}
