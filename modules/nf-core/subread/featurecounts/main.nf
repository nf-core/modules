// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SUBREAD_FEATURECOUNTS {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        single_end: Boolean,
        strandedness: String,
        bams: List<Path>,
        annotation: Path,
        subread_featurecounts_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        counts: file("*featureCounts.tsv"),
        summary: file("*featureCounts.tsv.summary"),
    )

    script:
    def args = subread_featurecounts_args ?: ''
    def prefix = output_prefix ?: id
    def paired_end = single_end ? '' : '-p'

    def strandedness_flag = 0
    if (strandedness == 'forward') {
        strandedness_flag = 1
    }
    else if (strandedness == 'reverse') {
        strandedness_flag = 2
    }
    """
    featureCounts \\
        ${args} \\
        ${paired_end} \\
        -T ${task.cpus} \\
        -a ${annotation} \\
        -s ${strandedness_flag} \\
        -o ${prefix}.featureCounts.tsv \\
        ${bams.join(' ')}
    """

    stub:
    def prefix = output_prefix ?: id
    """
    touch ${prefix}.featureCounts.tsv
    touch ${prefix}.featureCounts.tsv.summary
    """
}
