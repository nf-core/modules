// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PMDSHODH_FILTER {
    tag id
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    input:
    record(
        id: String,
        input: Path,
        fasta: Path?,
        fai: Path?,
        threshold: String,
        pmdshodh_filter_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id: id,
        bam: file("*.bam"),
        json: file("*.pmdshodh.json"),
    )

    script:
    def args = pmdshodh_filter_args ?: ''
    def prefix = output_prefix ?: id
    def reference = fasta ? "--reference ${fasta}" : ''
    if ("${input}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    pmdshodh \\
        filter \\
        --threshold ${threshold} \\
        ${reference} \\
        --summary ${prefix}.pmdshodh.json \\
        --threads ${task.cpus} \\
        ${args} \\
        --output ${prefix}.bam \\
        ${input}
    """

    stub:
    def prefix = output_prefix ?: id
    if ("${input}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"output_prefix\" to disambiguate!")
    }
    """
    touch ${prefix}.bam
    touch ${prefix}.pmdshodh.json
    """
}
