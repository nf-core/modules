// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_GROUP {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        strategy: String,
        fgumi_group_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("${prefix}.bam"),
        histogram: file("${prefix}.family_size_histogram.txt"),
        metrics: file("${prefix}.grouping_metrics.txt"),
    )

    script:
    def args = fgumi_group_args ?: ''
    prefix = output_prefix ?: "${id}_umi-grouped"

    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }

    """
    fgumi group \\
        --input ${bam} \\
        --output ${prefix}.bam \\
        --strategy ${strategy} \\
        --family-size-histogram ${prefix}.family_size_histogram.txt \\
        --grouping-metrics ${prefix}.grouping_metrics.txt \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = output_prefix ?: "${id}_umi-grouped"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.family_size_histogram.txt
    touch ${prefix}.grouping_metrics.txt
    """
}
