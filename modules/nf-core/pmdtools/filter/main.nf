// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PMDTOOLS_FILTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        bam: Path,
        bai: Path,
        reference: Path,
        threshold: String,
        samtools_calmd_args: String?,
        pmdtools_filter_args: String?,
        samtools_view_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
    )

    script:
    def args = samtools_calmd_args ?: ''
    def args2 = pmdtools_filter_args ?: ''
    def args3 = samtools_view_args ?: ''
    def split_cpus = Math.floor(task.cpus / 2)
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("[pmdtools/filter] Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    //threshold and header flags activate filtering function of pmdtools
    """
    samtools \\
        calmd \\
        ${bam} \\
        ${reference} \\
        ${args} \\
        -@ ${split_cpus} \\
    | pmdtools \\
        --threshold ${threshold} \\
        --header \\
        ${args2} \\
    | samtools \\
        view \\
        ${args3} \\
        -Sb \\
        - \\
        -@ ${split_cpus} \\
        -o ${prefix}.bam
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${bam}" == "${prefix}.bam") {
        error("[pmdtools/filter] Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    //threshold and header flags activate filtering function of pmdtools
    """
    touch ${prefix}.bam
    """
}
