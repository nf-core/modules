// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGBIO_GROUPREADSBYUMI {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        strategy: String,
        fgbio_groupreadsbyumi_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        histogram: file("*histogram.txt"),
        read_metrics: file("*read-metrics.txt"),
    )

    script:
    def args = fgbio_groupreadsbyumi_args ?: ''
    def prefix = output_prefix ?: "${id}_umi-grouped"
    def mem_gb = task.memory ? Math.max(1, task.memory.toGiga() - 1) : 8
    if (!task.memory) {
        log.info('[fgbio GroupReadsByUmi] Available memory not known - defaulting to 8GB. Specify process memory requirements to change this.')
    }
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    fgbio \\
        -Xmx${mem_gb}g \\
        --tmp-dir=. \\
        GroupReadsByUmi \\
        -s ${strategy} \\
        ${args} \\
        -i ${bam} \\
        -o ${prefix}.bam \\
        -f ${prefix}_histogram.txt \\
        --grouping-metrics ${prefix}_read-metrics.txt
    """

    stub:
    def prefix = output_prefix ?: "${id}_umi-grouped"
    if ("${bam}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}_histogram.txt
    touch ${prefix}_read-metrics.txt
    """
}
